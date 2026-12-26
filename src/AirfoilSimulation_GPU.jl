# ======================================================================
# Module AirfoilSimulation_GPU
# Two-dimensional airfoil flow simulation with a CUDA multigrid pressure solver
# ======================================================================

module AirfoilSimulation

using Printf
using Polyester
using CUDA
using HDF5

export read_setting, read_wing, allocate_sim, calbeta!, fs_predictor!, fs0!, fs1!,
       sor_row, fs2!, write_puv, ubc!, output, seedout, seedin!, main, run_simulation,
       TS_HEADER, ts_line

const PI_F = 3.141592653589793

# Allocate directly on the GPU when available; retain CPU fallback for tests and
# systems without CUDA.  This avoids zeroing a host copy before uploading state.
std_oa(::Type{T}, dims...) where {T} =
    (CUDA.functional() ? CUDA.zeros(T, dims...) : zeros(T, dims...))

@inline is_gpu_state(s) = s.U isa CuArray

function to_gpu_state(s)
    CUDA.functional() || return s
    return NamedTuple{keys(s)}(map(x -> x isa Array ? CuArray(x) : x, values(s)))
end

function cached_array!(cache, key::Symbol, ::Type{T}, dims::Tuple) where T
    array = get!(cache, key) do
        Array{T}(undef, dims)
    end
    if size(array) != dims
        array = Array{T}(undef, dims)
        cache[key] = array
    end
    return array
end

mutable struct PinnedHostVector{T}
    values::Vector{T}
end

function Base.deepcopy_internal(buffer::PinnedHostVector{T}, dict::IdDict) where T
    haskey(dict, buffer) && return dict[buffer]
    values = Base.deepcopy_internal(buffer.values, dict)
    CUDA.pin(values)
    copied = PinnedHostVector(values)
    dict[buffer] = copied
    return copied
end

function cached_pinned_vector!(cache, key::Symbol, ::Type{T}, n::Int) where T
    buffer = get(cache, key, nothing)
    if !(buffer isa PinnedHostVector{T}) || length(buffer.values) != n
        values = Vector{T}(undef, n)
        CUDA.pin(values)
        buffer = PinnedHostVector(values)
        cache[key] = buffer
    end
    return buffer.values
end

function copy_device_to_pinned_host_async!(dest::Vector{T}, src::CuArray{T}) where T
    length(dest) == length(src) ||
        throw(DimensionMismatch("host and device transfer buffers must have equal lengths"))
    stream = CUDA.stream()
    GC.@preserve dest src begin
        Base.unsafe_copyto!(pointer(dest), pointer(src), length(src);
            stream, async=true)
    end
    return stream
end

function copy_device_to_pinned_host!(dest::Vector{T}, src::CuArray{T}) where T
    stream=copy_device_to_pinned_host_async!(dest,src)
    CUDA.synchronize(stream; blocking=true)
    return dest
end

function copy_device_to_device!(dest::CuArray{T}, src::CuArray{T}) where T
    length(dest) == length(src) ||
        throw(DimensionMismatch("device transfer buffers must have equal lengths"))
    stream = CUDA.stream()
    GC.@preserve dest src begin
        Base.unsafe_copyto!(pointer(dest), pointer(src), length(src);
            stream, async=true)
    end
    return dest
end

function host_state(s, selected=keys(s); reuse=true)
    cache = if reuse && hasproperty(s, :HOST_CACHE)
        current = s.HOST_CACHE[]
        if current === nothing
            current = Dict{Symbol,Any}()
            s.HOST_CACHE[] = current
        end
        current
    else
        nothing
    end
    values_selected = map(selected) do key
        value = getproperty(s, key)
        if !(value isa CuArray)
            return value
        end
        if cache === nothing
            return Array(value)
        end
        host = get!(cache, key) do
            Array{eltype(value)}(undef, size(value))
        end
        copyto!(host, value)
        return host
    end
    return NamedTuple{selected}(values_selected)
end

# Fortran Ew.d edit descriptor
const EFMT = Dict(d => Printf.Format("%." * string(d - 1) * "e") for d in 1:12)
const SEED_EFMT = Printf.Format("%.16e")
function fE(x::Real, w::Int, d::Int)
    xf = Float64(x)
    if !isfinite(xf)
        return lpad(isnan(xf) ? "NaN" : (xf < 0 ? "-Infinity" : "Infinity"), w)
    end
    if xf == 0.0
        body = string("0.", "0"^d, "E+00")
    else
        t = Printf.format(EFMT[d], abs(xf))
        k = findfirst('e', t)
        mant = SubString(t, 1, k - 1)
        e10 = parse(Int, SubString(t, k + 1)) + 1
        digs = d > 1 ? string(mant[1], SubString(mant, 3)) : String(mant)
        ae = abs(e10)
        ex = ae < 100 ? string("E", e10 < 0 ? '-' : '+', lpad(ae, 2, '0')) :
             string(e10 < 0 ? '-' : '+', ae)
        body = string("0.", digs, ex)
    end
    s = xf < 0 ? string('-', body) : body
    return length(s) > w ? "*"^w : lpad(s, w)
end

@inline function write_bytes(io::IO, buffer::Vector{UInt8}, first::Int, count::Int)
    count <= 0 && return
    GC.@preserve buffer unsafe_write(io, pointer(buffer, first), UInt(count))
    return
end

@inline function append_repeated!(buffer::Vector{UInt8}, position::Int, byte::UInt8, count::Int)
    @inbounds for index in position:(position + count - 1)
        buffer[index] = byte
    end
    return position + count
end

@inline function append_unsigned!(buffer::Vector{UInt8}, position::Int, value::Int)
    if value >= 100
        buffer[position] = UInt8(Int('0') + div(value, 100))
        value %= 100
        buffer[position + 1] = UInt8(Int('0') + div(value, 10))
        buffer[position + 2] = UInt8(Int('0') + rem(value, 10))
        return position + 3
    elseif value >= 10
        buffer[position] = UInt8(Int('0') + div(value, 10))
        buffer[position + 1] = UInt8(Int('0') + rem(value, 10))
        return position + 2
    else
        buffer[position] = UInt8(Int('0') + value)
        return position + 1
    end
end

@inline function append_fixed_int!(buffer::Vector{UInt8}, position::Int,
                                   value::Int, width::Int)
    # The formatted output indices are nonnegative. Keep the same minimum
    # field width as Printf's `%Nd`, expanding naturally for larger indices.
    digits = ndigits(value)
    position = append_repeated!(buffer, position, UInt8(' '), max(width - digits, 0))
    divisor = 10 ^ (digits - 1)
    while divisor > 0
        buffer[position] = UInt8(Int('0') + div(value, divisor))
        value = rem(value, divisor)
        position += 1
        divisor = div(divisor, 10)
    end
    return position
end

@inline function write_unsigned(io::IO, value::Int)
    if value >= 100
        write(io, UInt8(Int('0') + div(value, 100)))
        value %= 100
        write(io, UInt8(Int('0') + div(value, 10)))
        write(io, UInt8(Int('0') + rem(value, 10)))
    elseif value >= 10
        write(io, UInt8(Int('0') + div(value, 10)))
        write(io, UInt8(Int('0') + rem(value, 10)))
    else
        write(io, UInt8(Int('0') + value))
    end
    return
end

@inline function write_repeated(io::IO, char::Char, count::Int)
    for _ in 1:count
        write(io, char)
    end
end

function format_fE!(output::Vector{UInt8}, position::Int, x::Real, w::Int, d::Int,
                    format_buffer::Vector{UInt8})
    xf = Float64(x)
    if !isfinite(xf)
        formatted = codeunits(fE(xf, w, d))
        copyto!(output, position, formatted, 1, length(formatted))
        return position + length(formatted)
    end

    negative = xf < 0
    if xf == 0.0
        body_length = d + 6
        body_length > w && return append_repeated!(output, position, UInt8('*'), w)
        position = append_repeated!(output, position, UInt8(' '), w - body_length)
        output[position] = UInt8('0')
        output[position + 1] = UInt8('.')
        position = append_repeated!(output, position + 2, UInt8('0'), d)
        output[position] = UInt8('E')
        output[position + 1] = UInt8('+')
        output[position + 2] = UInt8('0')
        output[position + 3] = UInt8('0')
        return position + 4
    end

    formatted_end = Printf.format(format_buffer, 1, EFMT[d], abs(xf))
    exponent_index = 1
    while format_buffer[exponent_index] != UInt8('e')
        exponent_index += 1
    end
    exponent_sign_index = exponent_index + 1
    exponent_sign = format_buffer[exponent_sign_index] == UInt8('-') ? -1 : 1
    exponent_value = 0
    for i in (exponent_sign_index + 1):(formatted_end - 1)
        exponent_value = 10 * exponent_value + Int(format_buffer[i] - UInt8('0'))
    end
    exponent = exponent_sign * exponent_value + 1
    exponent_abs = abs(exponent)
    body_length = (negative ? d + 7 : d + 6) +
        (exponent_abs >= 100 ? ndigits(exponent_abs) - 3 : 0)
    if body_length > w
        return append_repeated!(output, position, UInt8('*'), w)
    end

    position = append_repeated!(output, position, UInt8(' '), w - body_length)
    if negative
        output[position] = UInt8('-')
        position += 1
    end
    output[position] = UInt8('0')
    output[position + 1] = UInt8('.')
    output[position + 2] = format_buffer[1]
    position += 3
    if d > 1
        copyto!(output, position, format_buffer, 3, d - 1)
        position += d - 1
    end
    if exponent_abs < 100
        output[position] = UInt8('E')
        output[position + 1] = UInt8(exponent < 0 ? '-' : '+')
        position += 2
        if exponent_abs < 10
            output[position] = UInt8('0')
            position += 1
        end
    else
        output[position] = UInt8(exponent < 0 ? '-' : '+')
        position += 1
    end
    return append_unsigned!(output, position, exponent_abs)
end

function write_fE(io::IO, x::Real, w::Int, d::Int)
    return write_fE(io, x, w, d, Vector{UInt8}(undef, 64))
end

function write_fE(io::IO, x::Real, w::Int, d::Int, format_buffer::Vector{UInt8})
    xf = Float64(x)
    if !isfinite(xf)
        print(io, fE(xf, w, d))
        return
    end

    negative = xf < 0
    if xf == 0.0
        body_length = d + 6
        body_length > w && return write_repeated(io, '*', w)
        write_repeated(io, ' ', w - body_length)
        write(io, "0.")
        write_repeated(io, '0', d)
        write(io, "E+00")
        return nothing
    end

    formatted_end = Printf.format(format_buffer, 1, EFMT[d], abs(xf))
    exponent_index = 1
    while format_buffer[exponent_index] != UInt8('e')
        exponent_index += 1
    end
    exponent_sign_index = exponent_index + 1
    exponent_sign = format_buffer[exponent_sign_index] == UInt8('-') ? -1 : 1
    exponent_value = 0
    for i in (exponent_sign_index + 1):(formatted_end - 1)
        exponent_value = 10 * exponent_value + Int(format_buffer[i] - UInt8('0'))
    end
    exponent = exponent_sign * exponent_value + 1
    exponent_abs = abs(exponent)
    body_length = (negative ? d + 7 : d + 6) +
        (exponent_abs >= 100 ? ndigits(exponent_abs) - 3 : 0)
    if body_length > w
        write_repeated(io, '*', w)
        return nothing
    end

    write_repeated(io, ' ', w - body_length)
    negative && write(io, '-')
    write(io, "0.")
    write(io, format_buffer[1])
    d > 1 && write_bytes(io, format_buffer, 3, d - 1)
    if exponent_abs < 100
        write(io, 'E')
        write(io, exponent < 0 ? '-' : '+')
        exponent_abs < 10 && write(io, '0')
    else
        write(io, exponent < 0 ? '-' : '+')
    end
    write_unsigned(io, exponent_abs)
    return nothing
end

function write_seed_value(io::IO, value::Real, buffer::Vector{UInt8})
    formatted_end = Printf.format(buffer, 1, SEED_EFMT, Float64(value))
    buffer[formatted_end] = UInt8('\n')
    write_bytes(io, buffer, 1, formatted_end)
    return
end

@inline function append_seed_value!(output::Vector{UInt8}, position::Int,
                                    value::Real, format_buffer::Vector{UInt8})
    formatted_end = Printf.format(format_buffer, 1, SEED_EFMT, Float64(value))
    copyto!(output, position, format_buffer, 1, formatted_end - 1)
    output[position + formatted_end - 1] = UInt8('\n')
    return position + formatted_end
end

function write_seed_values!(io::IO, values, output::Vector{UInt8},
                            format_buffer::Vector{UInt8})
    position = 1
    @inbounds for value in values
        position = append_seed_value!(output, position, value, format_buffer)
        if position > length(output) - 32
            write_bytes(io, output, 1, position - 1)
            position = 1
        end
    end
    position > 1 && write_bytes(io, output, 1, position - 1)
    return nothing
end

a71(s::AbstractString) = first(rpad(s, 71), 71)

parse_f(s) = parse(Float64, replace(strip(s), r"[dD]" => "e"))
first_token(line) = split(line, r"[\s,]+"; keepempty=false)[1]

const TS_HEADER = "    NN     NUM    TIME    DIV         CFL         AVE.U        C_L      C_D     NCOUNT"

ts_line(num, time, div, cfl, usum, cl, cd, ncount) =
    @sprintf("%6d%8d%10.4f", num, num, time) *
    fE(div, 12, 4) * fE(cfl, 12, 4) * fE(usum, 12, 4) *
    @sprintf("%9.4f%9.4f%8d", cl, cd, ncount)

# ----------------------------------------------------------------------
# setting.dat 読み込み
# ----------------------------------------------------------------------
function read_setting(file::AbstractString)
    lines = readlines(file)
    ig = parse(Int, first_token(lines[1]))
    jg = parse(Int, first_token(lines[2]))
    igs = parse(Int, first_token(lines[3]))
    re = parse_f(first_token(lines[4]))
    deg = parse_f(first_token(lines[5]))
    dt = parse_f(first_token(lines[6]))
    nc = parse(Int, first_token(lines[7]))
    ng = parse(Int, first_token(lines[8]))
    field_ng = ng
    if length(lines) >= 12
        field_tokens = split(lines[12], r"[\s,]+"; keepempty=false)
        isempty(field_tokens) || (field_ng = parse(Int, field_tokens[1]))
    end
    xl = parse_f(first_token(lines[9]))
    yl = parse_f(first_token(lines[10]))
    nwing = String(strip(first_token(lines[11]), ['\'', '"']))
    return (;
        IG=ig, JG=jg, IGS=igs, RE=re, DEG=deg, DT=dt, NC=nc, NG=ng,
        FIELD_NG=field_ng,
        XL=xl, YL=yl, NWING=nwing,
    )
end

# ----------------------------------------------------------------------
# 配列確保（標準Array：1始まり、オフセットシフト考慮）
# ----------------------------------------------------------------------
function allocate_sim(p)
    ig, jg = p.IG, p.JG
    lx, ly = ig + 1, jg + 1

    # BETA/GAMMA: 0:(ig+1) -> 1:(ig+2)
    beta = std_oa(Float64, ig + 2, jg + 2, 2)
    fill!(beta, 1.0)
    gamma = std_oa(Float64, ig + 2, jg + 2, 2)

    state = (;
        IG=ig, JG=jg, LX=lx, LY=ly,
        RE=p.RE, DEG=p.DEG, DT=p.DT, NC=p.NC, NG=p.NG, FIELD_NG=p.FIELD_NG,
        XL=p.XL, YL=p.YL, NWING=p.NWING,
        # U, UT: 0:(ig+1), 0:(jg+1) -> 1:(ig+2), 1:(jg+2) (shift +1)
        U=std_oa(Float64, ig + 2, jg + 2, 2),
        UT=std_oa(Float64, ig + 2, jg + 2, 2),
        CNX_OLD=std_oa(Float64, ig + 1, jg + 1),
        CNY_OLD=std_oa(Float64, ig + 1, jg + 1),
        # P, PHI: -4:(ig+4) -> 1:(ig+9), -2:(jg+2) -> 1:(jg+5) (shift X:+5, Y:+3)
        P=std_oa(Float64, ig + 9, jg + 5),
        PHI=std_oa(Float64, ig + 9, jg + 5),
        BETA=beta, GAMMA=gamma,
        IDX=std_oa(Int, ig + 1, jg + 1),
        IDY=std_oa(Int, ig + 1, jg + 1),
        # 座標関連: -3:(lx+5) -> 1:(lx+9) (shift +4)
        X=std_oa(Float64, lx + 9), XX=std_oa(Float64, lx + 9),
        DX=std_oa(Float64, lx + 9), DXX=std_oa(Float64, lx + 9),
        Y=std_oa(Float64, ly + 9), YY=std_oa(Float64, ly + 9),
        DY=std_oa(Float64, ly + 9), DYY=std_oa(Float64, ly + 9),
        # 微分・係数関連: 0:(lx+2) -> 1:(lx+3) (shift +1)
        PDX=std_oa(Float64, lx + 3), PDXX=std_oa(Float64, lx + 3),
        DX2=std_oa(Float64, lx + 3), DXX2=std_oa(Float64, lx + 3),
        PDX2=std_oa(Float64, lx + 3), PDX3=std_oa(Float64, lx + 3),
        PDXX3=std_oa(Float64, lx + 3),
        PDY=std_oa(Float64, ly + 3), PDYY=std_oa(Float64, ly + 3),
        DY2=std_oa(Float64, ly + 3), DYY2=std_oa(Float64, ly + 3),
        PDY2=std_oa(Float64, ly + 3), PDY3=std_oa(Float64, ly + 3),
        PDYY3=std_oa(Float64, ly + 3),
        D_N=std_oa(Float64, jg + 1), D_E=std_oa(Float64, ig + 1),
        D_W=std_oa(Float64, ig + 1), D_S=std_oa(Float64, jg + 1),
        PDPHI=std_oa(Float64, ig + 1, jg + 1),
        ROWMAX=std_oa(Float64, jg),
        RHS=std_oa(Float64, ig, jg),
        GPU_DIV=std_oa(Float64,ig,jg), GPU_CFL=std_oa(Float64,ig,jg),
        GPU_USUM=std_oa(Float64,ig,jg), GPU_LIFT=std_oa(Float64,ig), GPU_DRAG=std_oa(Float64,jg),
        GPU_P_STN=std_oa(Float64,1),
        GPU_STATS=std_oa(Float64,5),
        MG_CACHE=Ref{Any}(nothing),
        # Reusable host-side output snapshots and byte buffers.  This keeps
        # repeated output from allocating a new Array for every device field.
        HOST_CACHE=Ref{Any}(nothing),
    )
    return to_gpu_state(state)
end

# ----------------------------------------------------------------------
# 翼ファイル読み込み
# ----------------------------------------------------------------------
field(line, a, b) = a > lastindex(line) ? "" : line[a:min(b, lastindex(line))]

function parse_f9(s0)
    s = replace(strip(s0), r"[dD]" => "e")
    isempty(s) && return 0.0
    (occursin('.', s) || occursin('e', s) || occursin('E', s)) && return parse(Float64, s)
    return parse(Int, s) / 1.0e5
end

function read_wing(file::AbstractString)
    lines = readlines(file)
    data = [rstrip(l, ['\r', '\n']) for l in lines[2:end] if !isempty(strip(l))]
    n = length(data)
    xt = zeros(n)
    yt = zeros(n)
    yb = zeros(n)
    for (k, l) in enumerate(data)
        vals = try
            (parse_f9(field(l, 1, 9)), parse_f9(field(l, 10, 18)), parse_f9(field(l, 19, 27)))
        catch
            v = parse_f.(split(l))
            (v[1], v[2], v[3])
        end
        xt[k], yt[k], yb[k] = vals
    end
    return xt, yt, yb
end

# ----------------------------------------------------------------------
# メッシュ生成 (calbeta!)
# ----------------------------------------------------------------------
function _calbeta_cpu!(s)
    ig, jg, lx, ly = s.IG, s.JG, s.LX, s.LY
    xl, yl, deg, dt, re = s.XL, s.YL, s.DEG, s.DT, s.RE
    x, xx, dx, dxx = s.X, s.XX, s.DX, s.DXX
    y, yy, dy, dyy = s.Y, s.YY, s.DY, s.DYY
    beta, gamma, idx, idy = s.BETA, s.GAMMA, s.IDX, s.IDY
    pdx, pdxx, dx2, dxx2, pdx2, pdx3, pdxx3 = s.PDX, s.PDXX, s.DX2, s.DXX2, s.PDX2, s.PDX3, s.PDXX3
    pdy, pdyy, dy2, dyy2, pdy2, pdy3, pdyy3 = s.PDY, s.PDYY, s.DY2, s.DYY2, s.PDY2, s.PDY3, s.PDYY3
    d_n, d_e, d_w, d_s, pdphi = s.D_N, s.D_E, s.D_W, s.D_S, s.PDPHI

    nwing_file = s.NWING
    if !isfile(nwing_file)
        println(" ERROR: Cannot open wing file: ", nwing_file)
        return 1
    end
    s.MG_CACHE[] = nothing

    xt, yt, yb = read_wing(nwing_file)
    igs = length(xt)
    @printf(" Detected wing data points (IGS) = %11d\n", igs)

    wng_xt = zeros(igs + 1)
    wng_xb = zeros(igs + 1)
    wng_yt = zeros(igs + 1)
    wng_yb = zeros(igs + 1)
    wng_xt[1:igs] .= xt
    wng_yt[1:igs] .= yt
    wng_yb[1:igs] .= yb

    x_temp = zeros(lx + 9)
    y_temp = zeros(ly + 9)

    theta = PI_F * deg / 180.0

    for ii in 1:igs
        twng_xt = wng_xt[ii] * cos(-theta) - wng_yt[ii] * sin(-theta)
        twng_yt = wng_xt[ii] * sin(-theta) + wng_yt[ii] * cos(-theta)
        twng_xb = wng_xt[ii] * cos(-theta) - wng_yb[ii] * sin(-theta)
        twng_yb = wng_xt[ii] * sin(-theta) + wng_yb[ii] * cos(-theta)

        wng_xt[ii] = twng_xt + xl * 0.5 - cos(theta) * 0.5
        wng_xb[ii] = twng_xb + xl * 0.5 - cos(theta) * 0.5
        wng_yt[ii] = twng_yt + yl * 0.5 + sin(theta) * 0.5 - 0.06
        wng_yb[ii] = twng_yb + yl * 0.5 + sin(theta) * 0.5 - 0.06
    end

    xalp1 = 1.0
    xalp2 = 3.0
    for i in 1:ig
        x1 = 2.0 * Float64(i) / Float64(ig) - 1.0
        x_temp[i + 4] = xl * (((xalp1 * (x1^xalp2) + x1) * 0.5) / (xalp1 + 1.0) + 0.5)
    end
    yalp1 = 1.0
    yalp2 = 5.0
    for j in 1:jg
        y1 = 2.0 * Float64(j) / Float64(jg) - 1.0
        y_temp[j + 4] = yl * (((yalp1 * (y1^yalp2) + y1) * 0.5) / (yalp1 + 1.0) + 0.5)
    end

    # 仮想境界条件の拡張 (shift +4: i=0 -> 4, i=-1 -> 3, ...)
    x_temp[0 + 4] = 0.0
    x_temp[-1 + 4] = -x_temp[1 + 4]
    x_temp[-2 + 4] = -x_temp[2 + 4]
    x_temp[-3 + 4] = -x_temp[3 + 4]
    x_temp[ig + 1 + 4] = 2.0 * xl - x_temp[ig - 1 + 4]
    x_temp[ig + 2 + 4] = 2.0 * xl - x_temp[ig - 2 + 4]
    x_temp[ig + 3 + 4] = 2.0 * xl - x_temp[ig - 3 + 4]
    x_temp[ig + 4 + 4] = 2.0 * xl - x_temp[ig - 4 + 4]
    x_temp[ig + 5 + 4] = 2.0 * xl - x_temp[ig - 5 + 4]

    y_temp[0 + 4] = 0.0
    y_temp[-1 + 4] = -y_temp[1 + 4]
    y_temp[-2 + 4] = -y_temp[2 + 4]
    y_temp[-3 + 4] = -y_temp[3 + 4]
    y_temp[jg + 1 + 4] = 2.0 * yl - y_temp[jg - 1 + 4]
    y_temp[jg + 2 + 4] = 2.0 * yl - y_temp[jg - 2 + 4]
    y_temp[jg + 3 + 4] = 2.0 * yl - y_temp[jg - 3 + 4]
    y_temp[jg + 4 + 4] = 2.0 * yl - y_temp[jg - 4 + 4]
    y_temp[jg + 5 + 4] = 2.0 * yl - y_temp[jg - 5 + 4]

    for i in -2:(lx + 5)
        x[i + 4] = x_temp[i + 4]
        dx[i + 4] = x[i + 4] - x[i - 1 + 4]
        xx[i + 4] = (x[i + 4] + x[i - 1 + 4]) * 0.5
        dxx[i + 4] = xx[i + 4] - xx[i - 1 + 4]
    end
    for j in -2:(ly + 5)
        y[j + 4] = y_temp[j + 4]
        dy[j + 4] = y[j + 4] - y[j - 1 + 4]
        yy[j + 4] = (y[j + 4] + y[j - 1 + 4]) * 0.5
        dyy[j + 4] = yy[j + 4] - yy[j - 1 + 4]
    end

    for i in 0:ig, j in 0:jg
        beta[i + 1, j + 1, 1] = 1.0
        beta[i + 1, j + 1, 2] = 1.0
    end

    # --- BETA(:,:,1) (u-points) and GAMMA ---
    for i in 0:ig
        ib = 0
        it = 0
        xi = x[i + 4]
        for ii in 1:igs
            if (xi < wng_xb[ii + 1]) && (xi >= wng_xb[ii]); ib = ii; end
            if (xi < wng_xt[ii + 1]) && (xi >= wng_xt[ii]); it = ii; end
        end
        (ib * it == 0) && continue
        xta = xi - wng_xt[it]
        xba = xi - wng_xb[ib]
        xtb = wng_xt[it + 1] - xi
        xbb = wng_xb[ib + 1] - xi
        yt = (wng_yt[it] * xtb + wng_yt[it + 1] * xta) / (xta + xtb)
        yb = (wng_yb[ib] * xbb + wng_yb[ib + 1] * xba) / (xba + xbb)
        for j in 0:jg
            yyj = yy[j + 4]
            if (yyj >= yb) && (yyj < yt)
                beta[i + 1, j + 1, 1] = 0.0
            end
            if (yyj <= yb) && (yy[j + 1 + 4] > yb)
                gamma[i + 1, j + 1, 1] = (yb - yyj) / (yb - yy[j - 1 + 4])
            end
            if (yyj >= yt) && (yy[j - 1 + 4] < yt)
                gamma[i + 1, j + 1, 1] = (yyj - yt) / (yy[j + 1 + 4] - yt)
            end
        end
    end

    # --- BETA(:,:,2) (v-points) ---
    for i in 0:ig
        ib = 0
        it = 0
        xxi = xx[i + 4]
        for ii in 1:igs
            if (xxi < wng_xb[ii + 1]) && (xxi >= wng_xb[ii]); ib = ii; end
            if (xxi < wng_xt[ii + 1]) && (xxi >= wng_xt[ii]); it = ii; end
        end
        (ib * it == 0) && continue
        xta = xxi - wng_xt[it]
        xba = xxi - wng_xb[ib]
        xtb = wng_xt[it + 1] - xxi
        xbb = wng_xb[ib + 1] - xxi
        yt = (wng_yt[it] * xtb + wng_yt[it + 1] * xta) / (xta + xtb)
        yb = (wng_yb[ib] * xbb + wng_yb[ib + 1] * xba) / (xba + xbb)
        for j in 0:jg
            yj = y[j + 4]
            if (yj >= yb) && (yj < yt)
                beta[i + 1, j + 1, 2] = 0.0
            end
        end
    end

    println(" GRID GENERATION OK!")

    for i in 1:ig, j in 1:(jg - 1)
        idx[i + 1, j + 1] = 4 * Int(beta[i + 1, j - 1 + 1, 1]) + 2 * Int(beta[i + 1, j + 1, 1]) + 1 * Int(beta[i + 1, j + 1 + 1, 1])
        idy[i + 1, j + 1] = 4 * Int(beta[i - 1 + 1, j + 1, 2]) + 2 * Int(beta[i + 1, j + 1, 2]) + 1 * Int(beta[i + 1 + 1, j + 1, 2])
    end

    for i in 0:(ig + 1)
        dx2[i + 1] = dx[i + 4] + dx[i + 1 + 4]
        dxx2[i + 1] = dxx[i + 4] + dxx[i + 1 + 4]
        pdx[i + 1] = 1.0 / dx[i + 4]
        pdxx[i + 1] = 1.0 / dxx[i + 4]
        pdx2[i + 1] = 1.0 / (dx[i + 4] + dx[i + 1 + 4])
        pdx3[i + 1] = 1.0 / (dx[i + 4] * dx[i + 1 + 4] * (dx[i + 4] + dx[i + 1 + 4]))
        pdxx3[i + 1] = 1.0 / (dxx[i + 4] * dxx[i + 1 + 4] * (dxx[i + 4] + dxx[i + 1 + 4]))
    end
    for j in 0:(jg + 1)
        dy2[j + 1] = dy[j + 4] + dy[j + 1 + 4]
        dyy2[j + 1] = dyy[j + 4] + dyy[j + 1 + 4]
        pdy[j + 1] = 1.0 / dy[j + 4]
        pdyy[j + 1] = 1.0 / dyy[j + 4]
        pdy2[j + 1] = 1.0 / (dy[j + 4] + dy[j + 1 + 4])
        pdy3[j + 1] = 1.0 / (dy[j + 4] * dy[j + 1 + 4] * (dy[j + 4] + dy[j + 1 + 4]))
        pdyy3[j + 1] = 1.0 / (dyy[j + 4] * dyy[j + 1 + 4] * (dyy[j + 4] + dyy[j + 1 + 4]))
    end

    for i in 1:ig
        d_w[i + 1] = pdx[i + 1] * pdxx[i + 1]
        d_e[i + 1] = pdx[i + 1] * pdxx[i + 1 + 1]
    end
    for j in 1:jg
        d_s[j + 1] = pdy[j + 1] * pdyy[j + 1]
        d_n[j + 1] = pdy[j + 1] * pdyy[j + 1 + 1]
    end
    for i in 1:ig, j in 1:jg
        pdphi[i + 1, j + 1] = 1.0 / (d_w[i + 1] + d_e[i + 1] + d_s[j + 1] + d_n[j + 1])
    end

    dfn = 0.0
    for i in 1:ig, j in 1:jg
        dfnn = dt / re * (1.0 / (dx[i + 4]^2) + 1.0 / (dy[j + 4]^2))
        dfn = max(dfn, dfnn)
    end
    println(lpad("DIFFUSION NUMBER = ", 20), fE(dfn, 11, 4))

    return 0
end

function calbeta!(s)
    is_gpu_state(s) || return _calbeta_cpu!(s)
    host = host_state(s; reuse=false)
    result = _calbeta_cpu!(host)
    for (destination, source) in zip(values(s), values(host))
        destination isa CuArray && copyto!(destination, source)
    end
    s.MG_CACHE[] = nothing
    return result
end

# ----------------------------------------------------------------------
# 予測子ステップ (fs_predictor!) - `@batch` および `@inbounds @fastmath` による高速化
# ----------------------------------------------------------------------
function fs_predictor!(s, first_step::Bool)
    is_gpu_state(s) && return gpu_fs_predictor!(s, first_step)
    ig, jg, re, dt = s.IG, s.JG, s.RE, s.DT
    u, ut, p, beta, gamma, idx = s.U, s.UT, s.P, s.BETA, s.GAMMA, s.IDX
    cnx_old, cny_old = s.CNX_OLD, s.CNY_OLD
    pdx, pdxx, dx, dx2, pdx2, pdx3, pdxx3, dxx, dxx2 = s.PDX, s.PDXX, s.DX, s.DX2, s.PDX2, s.PDX3, s.PDXX3, s.DXX, s.DXX2
    pdy, pdyy, dy, dy2, pdy2, pdy3, dyy, dyy2, pdyy3 = s.PDY, s.PDYY, s.DY, s.DY2, s.PDY2, s.PDY3, s.DYY, s.DYY2, s.PDYY3

    pre = 1.0 / re

    # ---- u-momentum ----
    # i in 1:ig, j in 1:jg
    # shift: u, ut, beta, gamma: +1
    # p: X:+5, Y:+3
    # dx, dxx: +4; dy, dyy: +4
    # pdx, pdxx, dx2, pdx2, pdx3: +1
    # pdy, pdyy, dy2, pdy2, pdy3, pdyy3: +1
    @batch for j in 1:jg
        @inbounds @fastmath for i in 1:ig
            if beta[i + 1, j + 1, 1] == 1.0
                ududx = 0.5 * ((u[i + 1 + 1, j + 1, 1] + u[i + 1, j + 1, 1]) * (u[i + 1 + 1, j + 1, 1] - u[i + 1, j + 1, 1]) * pdx[i + 1 + 1] * dx[i + 4] +
                        (u[i + 1, j + 1, 1] + u[i - 1 + 1, j + 1, 1]) * (u[i + 1, j + 1, 1] - u[i - 1 + 1, j + 1, 1]) * pdx[i + 1] * dx[i + 1 + 4]) * pdx2[i + 1]
                vdudy = 0.5 * ((u[i + 1 + 1, j + 1, 2] * dx[i + 4] + u[i + 1, j + 1, 2] * dx[i + 1 + 4]) * (u[i + 1, j + 1 + 1, 1] - u[i + 1, j + 1, 1]) * pdyy[j + 1 + 1] +
                        (u[i + 1 + 1, j - 1 + 1, 2] * dx[i + 4] + u[i + 1, j - 1 + 1, 2] * dx[i + 1 + 4]) * (u[i + 1, j + 1, 1] - u[i + 1, j - 1 + 1, 1]) * pdyy[j + 1]) * pdx2[i + 1]
                u_con = ududx + vdudy

                uvisx = (dx[i + 1 + 4] * u[i - 1 + 1, j + 1, 1] - dx2[i + 1] * u[i + 1, j + 1, 1] + dx[i + 4] * u[i + 1 + 1, j + 1, 1]) * 2.0 * pdx3[i + 1] * pre
                uvisy = (dyy[j + 1 + 4] * u[i + 1, j - 1 + 1, 1] - dyy2[j + 1] * u[i + 1, j + 1, 1] + dyy[j + 4] * u[i + 1, j + 1 + 1, 1]) * 2.0 * pdyy3[j + 1] * pre
                u_vis = uvisx + uvisy

                dpdx = (p[i + 1 + 5, j + 3] - p[i + 5, j + 3]) * pdxx[i + 1 + 1]

                val = u_con - u_vis + dpdx
                if first_step
                    ut[i + 1, j + 1, 1] = u[i + 1, j + 1, 1] - dt * val
                else
                    ut[i + 1, j + 1, 1] = (u[i + 1, j + 1, 1] - dt * (val * 1.5 - cnx_old[i + 1, j + 1] * 0.5)) * beta[i + 1, j + 1, 1]
                end
                cnx_old[i + 1, j + 1] = val
            end
        end
    end

    # ---- v-momentum ----
    # i in 1:ig, j in 1:(jg-1)
    @batch for j in 1:(jg - 1)
        @inbounds @fastmath for i in 1:ig
            if beta[i + 1, j + 1, 2] == 1.0
                udvdx = 0.5 * ((u[i + 1, j + 1 + 1, 1] * dy[j + 4] + u[i + 1, j + 1, 1] * dy[j + 1 + 4]) * (u[i + 1 + 1, j + 1, 2] - u[i + 1, j + 1, 2]) * pdxx[i + 1 + 1] +
                        (u[i - 1 + 1, j + 1 + 1, 1] * dy[j + 4] + u[i - 1 + 1, j + 1, 1] * dy[j + 1 + 4]) * (u[i + 1, j + 1, 2] - u[i - 1 + 1, j + 1, 2]) * pdxx[i + 1]) * pdy2[j + 1]
                vdvdy = 0.5 * ((u[i + 1, j + 1 + 1, 2] + u[i + 1, j + 1, 2]) * (u[i + 1, j + 1 + 1, 2] - u[i + 1, j + 1, 2]) * pdy[j + 1 + 1] * dy[j + 4] +
                        (u[i + 1, j + 1, 2] + u[i + 1, j - 1 + 1, 2]) * (u[i + 1, j + 1, 2] - u[i + 1, j - 1 + 1, 2]) * pdy[j + 1] * dy[j + 1 + 4]) * pdy2[j + 1]
                v_con = udvdx + vdvdy

                vvisx = (dxx[i + 1 + 4] * u[i - 1 + 1, j + 1, 2] - dxx2[i + 1] * u[i + 1, j + 1, 2] + dxx[i + 4] * u[i + 1 + 1, j + 1, 2]) * 2.0 * pdxx3[i + 1] * pre
                vvisy = (dy[j + 1 + 4] * u[i + 1, j - 1 + 1, 2] - dy2[j + 1] * u[i + 1, j + 1, 2] + dy[j + 4] * u[i + 1, j + 1 + 1, 2]) * 2.0 * pdy3[j + 1] * pre
                v_vis = vvisx + vvisy

                dpdy = (p[i + 5, j + 1 + 3] - p[i + 5, j + 3]) * pdyy[j + 1 + 1]

                val = v_con - v_vis + dpdy
                if first_step
                    ut[i + 1, j + 1, 2] = (u[i + 1, j + 1, 2] - dt * val) * beta[i + 1, j + 1, 2]
                else
                    ut[i + 1, j + 1, 2] = (u[i + 1, j + 1, 2] - dt * (val * 1.5 - cny_old[i + 1, j + 1] * 0.5)) * beta[i + 1, j + 1, 2]
                end
                cny_old[i + 1, j + 1] = val
            end
        end
    end

    # ---- cut-cell correction near the wing surface ----
    @batch for i in 1:ig
        @inbounds for j in 1:jg
            if idx[i + 1, j + 1] == 3
                ut[i + 1, j + 1, 1] = ut[i + 1, j + 1 + 1, 1] * gamma[i + 1, j + 1, 1]
            end
            if idx[i + 1, j + 1] == 5
                ut[i + 1, j + 1, 1] = ut[i + 1, j - 1 + 1, 1] * gamma[i + 1, j + 1, 1]
            end
        end
    end
    return nothing
end

function fs0!(s)
    is_gpu_state(s) && return gpu_fs0!(s)
    ig, jg = s.IG, s.JG
    u, p, beta = s.U, s.P, s.BETA
    @batch for j in 0:(jg + 1)
        @inbounds for i in 0:(ig + 1)
            u[i + 1, j + 1, 1] = 1.0 * beta[i + 1, j + 1, 1]
            u[i + 1, j + 1, 2] = 0.0 * beta[i + 1, j + 1, 2]
        end
    end
    # P: -4:(ig+4), -2:(jg+2) -> 1:(ig+9), 1:(jg+5)
    fill!(p, 0.0)
    fs_predictor!(s, true)
end

fs1!(s) = fs_predictor!(s, false)

# ----------------------------------------------------------------------
# 圧力ポアソン方程式 (sor_row / fs2!)
# ----------------------------------------------------------------------
@inline function sor_row_impl(phi, d_w, d_e, d_s, d_n, rhs, pdphi, omg, ig, j, color,
                              ::Val{TRACK_MAX}) where {TRACK_MAX}
    j_start = 1 + ((j + color) & 1)
    m = 0.0
    # phi has shift X:+5, Y:+3.
    # d_w, d_e, pdphi, rhs have shift +1 (or rhs 1-based)
    pj = j + 3
    @inbounds @fastmath for i in j_start:2:ig
        pi = i + 5
        phi_calc = (d_w[i + 1] * phi[pi - 1, pj] + d_e[i + 1] * phi[pi + 1, pj] +
            d_s[j + 1] * phi[pi, pj - 1] + d_n[j + 1] * phi[pi, pj + 1] - rhs[i, j]) * pdphi[i + 1, j + 1]
        phidif = phi_calc - phi[pi, pj]
        phi[pi, pj] = phi[pi, pj] + omg * phidif
        if TRACK_MAX
            a = abs(phidif)
            if a > m
                m = a
            end
        end
    end
    return m
end

sor_row(phi, d_w, d_e, d_s, d_n, rhs, pdphi, omg, ig, j, color) =
    sor_row_impl(phi, d_w, d_e, d_s, d_n, rhs, pdphi, omg, ig, j, color, Val(true))

# Multigrid work arrays use the same shifted layout as PHI, so every level can
# reuse the optimized red-black SOR row kernel above.
function mg_boundary!(v, nx, ny)
    @inbounds begin
        for i in 1:nx
            v[i+5, 3] = v[i+5, 4]
            v[i+5, ny+4] = v[i+5, ny+3]
        end
        for j in 1:ny
            v[5, j+3] = v[6, j+3]
            v[nx+6, j+3] = v[nx+5, j+3]
        end
    end
    return v
end

function mg_smooth!(L, sweeps, omega)
    nx, ny = L.nx, L.ny
    v, b = L.v, L.b
    for _ in 1:sweeps, color in 0:1
        if Threads.nthreads() > 1 && nx * ny >= 2048 * Threads.nthreads()
            @batch minbatch=16 for j in 1:ny
                sor_row_impl(v, L.wx, L.ex, L.sy, L.nyc,
                    b, L.pdphi, omega, nx, j, color, Val(false))
            end
        else
            @inbounds for j in 1:ny
                sor_row_impl(v, L.wx, L.ex, L.sy, L.nyc, b, L.pdphi, omega,
                    nx, j, color, Val(false))
            end
        end
        mg_boundary!(v, nx, ny)
    end
    return v
end

function mg_residual!(r, L, ::Val{CHECK_MAX}) where {CHECK_MAX}
    nx, ny = L.nx, L.ny
    v, b = L.v, L.b
    wx, ex, sy, nyc = L.wx, L.ex, L.sy, L.nyc
    rmax = 0.0
    @inbounds for j in 1:ny, i in 1:nx
        ii, jj = i+5, j+3
        diag = wx[i+1] + ex[i+1] + sy[j+1] + nyc[j+1]
        # Residual in the legacy equation convention: sum(c*neighbor)-diag*v=b.
        ri = b[i,j] - (wx[i+1]*v[ii-1,jj] + ex[i+1]*v[ii+1,jj] +
            sy[j+1]*v[ii,jj-1] + nyc[j+1]*v[ii,jj+1] - diag*v[ii,jj])
        r[i,j] = ri
        if CHECK_MAX
            rmax = max(rmax, abs(ri) / diag)
        end
    end
    return rmax
end

mg_residual!(r, L) = mg_residual!(r, L, Val(true))

function mg_vcycle!(levels, level, sweeps, omega)
    L = levels[level]
    if level == length(levels)
        mg_smooth!(L, 16, omega)
        return
    end
    mg_smooth!(L, sweeps, omega)
    mg_residual!(L.r, L, Val(false))
    C = levels[level+1]
    @inbounds for j in 1:C.ny, i in 1:C.nx
        # Conservative 2x2 restriction for cell-centered residuals.
        C.b[i,j] = 0.25 * (L.r[2i-1,2j-1] + L.r[2i,2j-1] + L.r[2i-1,2j] + L.r[2i,2j])
    end
    fill!(C.v, 0.0)
    mg_boundary!(C.v, C.nx, C.ny)
    mg_vcycle!(levels, level+1, sweeps, omega)
    @inbounds for j in 1:C.ny, i in 1:C.nx
        correction = C.v[i+5,j+3]
        fi, fj = 2i+4, 2j+2
        L.v[fi,fj] += correction
        L.v[fi+1,fj] += correction
        L.v[fi,fj+1] += correction
        L.v[fi+1,fj+1] += correction
    end
    mg_boundary!(L.v, L.nx, L.ny)
    mg_smooth!(L, sweeps, omega)
    return
end

function mg_hierarchy(s, rhs)
    nx, ny = s.IG, s.JG
    wx, ex = copy(s.D_W), copy(s.D_E)
    sy, nyc = copy(s.D_S), copy(s.D_N)
    pdphi = copy(s.PDPHI)
    v = copy(s.PHI)
    mg_boundary!(v, nx, ny)
    b = rhs === s.RHS ? rhs : copy(rhs)
    r = zeros(Float64, nx, ny)
    first_level = (; nx, ny, wx, ex, sy, nyc, pdphi, v, b, r)
    levels = [first_level]
    while nx % 2 == 0 && ny % 2 == 0 && nx >= 8 && ny >= 8
        fine = levels[end]
        nx ÷= 2
        ny ÷= 2
        # Rediscretize the variable-coefficient operator at twice the mesh spacing.
        wx, ex = zeros(Float64, nx+1), zeros(Float64, nx+1)
        sy, nyc = zeros(Float64, ny+1), zeros(Float64, ny+1)
        @inbounds for i in 1:nx
            wx[i+1] = 0.25 * (fine.wx[2i] + fine.wx[2i+1])
            ex[i+1] = 0.25 * (fine.ex[2i] + fine.ex[2i+1])
        end
        @inbounds for j in 1:ny
            sy[j+1] = 0.25 * (fine.sy[2j] + fine.sy[2j+1])
            nyc[j+1] = 0.25 * (fine.nyc[2j] + fine.nyc[2j+1])
        end
        wx[1], ex[1], sy[1], nyc[1] = wx[2], ex[2], sy[2], nyc[2]
        pdphi = zeros(Float64, nx+1, ny+1)
        @inbounds for j in 1:ny, i in 1:nx
            pdphi[i+1,j+1] = inv(wx[i+1] + ex[i+1] + sy[j+1] + nyc[j+1])
        end
        v = zeros(Float64, nx+9, ny+5)
        b = zeros(Float64, nx, ny)
        r = zeros(Float64, nx, ny)
        push!(levels, (; nx, ny, wx, ex, sy, nyc, pdphi, v, b, r))
    end
    return levels
end

function mg_solve_levels!(s, levels::Vector{L}; tolerance, max_cycles, sweeps, omega) where {L}
    fine = first(levels)
    residual_max = Inf
    cycles = 0
    for cycle in 1:max_cycles
        mg_vcycle!(levels, 1, sweeps, omega)
        residual_max = mg_residual!(fine.r, fine, Val(true))
        cycles = cycle
        residual_max < tolerance && break
    end
    copyto!(s.PHI, fine.v)
    return cycles, residual_max
end

# GPU velocity predictor kernels.  State arrays remain device resident throughout
# the time loop; each thread owns one staggered-grid cell.
function gpu_fs0_kernel!(u,beta,ig,jg)
    tid = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    nx, ny = ig + 2, jg + 2
    if tid <= nx * ny
        i = mod(tid - 1, nx) + 1
        j = div(tid - 1, nx) + 1
        u[i,j,1] = beta[i,j,1]
        u[i,j,2] = 0.0 * beta[i,j,2]
    end
    return
end

function gpu_predictor_kernel!(u,ut,p,beta,cnx_old,cny_old,
    pdx,pdxx,dx,dx2,pdx2,pdx3,pdxx3,dxx,dxx2,
    pdy,pdyy,dy,dy2,pdy2,pdy3,dyy,dyy2,pdyy3,
    ig,jg,re,dt,first_step)
    i=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    j=(CUDA.blockIdx().y-1)*CUDA.blockDim().y+CUDA.threadIdx().y
    if i<=ig && j<=jg
        pre = 1.0 / re
        if beta[i+1,j+1,1] == 1.0
            ududx = 0.5 * ((u[i+2,j+1,1] + u[i+1,j+1,1]) * (u[i+2,j+1,1] - u[i+1,j+1,1]) * pdx[i+2] * dx[i+4] +
                (u[i+1,j+1,1] + u[i,j+1,1]) * (u[i+1,j+1,1] - u[i,j+1,1]) * pdx[i+1] * dx[i+5]) * pdx2[i+1]
            vdudy = 0.5 * ((u[i+2,j+1,2] * dx[i+4] + u[i+1,j+1,2] * dx[i+5]) * (u[i+1,j+2,1] - u[i+1,j+1,1]) * pdyy[j+2] +
                (u[i+2,j,2] * dx[i+4] + u[i+1,j,2] * dx[i+5]) * (u[i+1,j+1,1] - u[i+1,j,1]) * pdyy[j+1]) * pdx2[i+1]
            u_con = ududx + vdudy
            uvisx = (dx[i+5] * u[i,j+1,1] - dx2[i+1] * u[i+1,j+1,1] + dx[i+4] * u[i+2,j+1,1]) * 2.0 * pdx3[i+1] * pre
            uvisy = (dyy[j+5] * u[i+1,j,1] - dyy2[j+1] * u[i+1,j+1,1] + dyy[j+4] * u[i+1,j+2,1]) * 2.0 * pdyy3[j+1] * pre
            dpdx = (p[i+6,j+3] - p[i+5,j+3]) * pdxx[i+2]
            val = u_con - (uvisx + uvisy) + dpdx
            if first_step
                ut[i+1,j+1,1] = u[i+1,j+1,1] - dt * val
            else
                ut[i+1,j+1,1] = (u[i+1,j+1,1] - dt * (val * 1.5 - cnx_old[i+1,j+1] * 0.5)) * beta[i+1,j+1,1]
            end
            cnx_old[i+1,j+1] = val
        end
        if j < jg && beta[i+1,j+1,2] == 1.0
            udvdx = 0.5 * ((u[i+1,j+2,1] * dy[j+4] + u[i+1,j+1,1] * dy[j+5]) * (u[i+2,j+1,2] - u[i+1,j+1,2]) * pdxx[i+2] +
                (u[i,j+2,1] * dy[j+4] + u[i,j+1,1] * dy[j+5]) * (u[i+1,j+1,2] - u[i,j+1,2]) * pdxx[i+1]) * pdy2[j+1]
            vdvdy = 0.5 * ((u[i+1,j+2,2] + u[i+1,j+1,2]) * (u[i+1,j+2,2] - u[i+1,j+1,2]) * pdy[j+2] * dy[j+4] +
                (u[i+1,j+1,2] + u[i+1,j,2]) * (u[i+1,j+1,2] - u[i+1,j,2]) * pdy[j+1] * dy[j+5]) * pdy2[j+1]
            v_con = udvdx + vdvdy
            vvisx = (dxx[i+5] * u[i,j+1,2] - dxx2[i+1] * u[i+1,j+1,2] + dxx[i+4] * u[i+2,j+1,2]) * 2.0 * pdxx3[i+1] * pre
            vvisy = (dy[j+5] * u[i+1,j,2] - dy2[j+1] * u[i+1,j+1,2] + dy[j+4] * u[i+1,j+2,2]) * 2.0 * pdy3[j+1] * pre
            dpdy = (p[i+5,j+4] - p[i+5,j+3]) * pdyy[j+2]
            val = v_con - (vvisx + vvisy) + dpdy
            if first_step
                ut[i+1,j+1,2] = (u[i+1,j+1,2] - dt * val) * beta[i+1,j+1,2]
            else
                ut[i+1,j+1,2] = (u[i+1,j+1,2] - dt * (val * 1.5 - cny_old[i+1,j+1] * 0.5)) * beta[i+1,j+1,2]
            end
            cny_old[i+1,j+1] = val
        end
    end
    return
end

function gpu_cutcell_kernel!(ut,gamma,idx,ig,jg)
    i=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    j=(CUDA.blockIdx().y-1)*CUDA.blockDim().y+CUDA.threadIdx().y
    if i<=ig && j<=jg
        if idx[i+1,j+1] == 3
            ut[i+1,j+1,1] = ut[i+1,j+2,1] * gamma[i+1,j+1,1]
        end
        if idx[i+1,j+1] == 5
            ut[i+1,j+1,1] = ut[i+1,j,1] * gamma[i+1,j+1,1]
        end
    end
    return
end

function gpu_fs_predictor!(s, first_step)
    ig,jg=s.IG,s.JG
    threads=(32,8)
    blocks=(cld(ig,threads[1]),cld(jg,threads[2]))
    if first_step
        fill!(s.P,0.0)
        CUDA.@cuda threads=CUDA_THREADS blocks=cld((ig+2)*(jg+2),CUDA_THREADS) gpu_fs0_kernel!(
            s.U,s.BETA,ig,jg)
    end
    CUDA.@cuda threads=threads blocks=blocks gpu_predictor_kernel!(
        s.U,s.UT,s.P,s.BETA,s.CNX_OLD,s.CNY_OLD,
        s.PDX,s.PDXX,s.DX,s.DX2,s.PDX2,s.PDX3,s.PDXX3,s.DXX,s.DXX2,
        s.PDY,s.PDYY,s.DY,s.DY2,s.PDY2,s.PDY3,s.DYY,s.DYY2,s.PDYY3,
        ig,jg,s.RE,s.DT,first_step)
    CUDA.@cuda threads=threads blocks=blocks gpu_cutcell_kernel!(
        s.UT,s.GAMMA,s.IDX,ig,jg)
    return nothing
end

function gpu_fs0!(s)
    return gpu_fs_predictor!(s,true)
end

# CUDA kernels for the multigrid pressure solve.  Each color updates independent
# cells, so the red-black SOR ordering remains the same as in sor_row_impl.
struct GPUMGResult
    cycles::Int64
    residual::Float64
    failed::Bool
end

mutable struct GPUMultigridCache{L,R}
    levels::Vector{L}
    graph::Any
    executable::Any
    cycle_graph::Any
    result::R
    result_history::R
    host_result::Vector{GPUMGResult}
    host_result_history::Vector{GPUMGResult}
    history_cursor::Int
    history_count::Int
    graph_params::Any
end

function Base.deepcopy_internal(cache::GPUMultigridCache{L,R}, dict::IdDict) where {L,R}
    haskey(dict,cache) && return dict[cache]
    host_result=copy(cache.host_result)
    CUDA.pin(host_result)
    host_result_history=copy(cache.host_result_history)
    CUDA.pin(host_result_history)
    copied = GPUMultigridCache(Base.deepcopy_internal(cache.levels,dict),nothing,nothing,
        nothing,Base.deepcopy_internal(cache.result,dict),
        Base.deepcopy_internal(cache.result_history,dict),host_result,
        host_result_history,0,0,nothing)
    dict[cache] = copied
    return copied
end

function gpu_queue_run_result!(cache::GPUMultigridCache)
    cache.history_count < length(cache.result_history) ||
        error("GPU multigrid result history must be collected before it fills")
    cache.history_cursor=mod1(cache.history_cursor+1,length(cache.result_history))
    cache.history_count+=1
    return cache.history_cursor
end

function gpu_collect_run_results!(s; already_copied=false)
    cache=s.MG_CACHE[]
    cache isa GPUMultigridCache || return 0
    count=cache.history_count
    count==0 && return 0
    if !already_copied
        copy_device_to_pinned_host!(cache.host_result_history,cache.result_history)
    end
    capacity=length(cache.host_result_history)
    first_slot=mod1(cache.history_cursor-count+1,capacity)
    for offset in 0:(count-1)
        slot=mod1(first_slot+offset,capacity)
        result=cache.host_result_history[slot]
        if result.failed
            @warn "multigrid pressure solve reached cycle limit" cycles=result.cycles residual=result.residual
        end
    end
    result=cache.host_result_history[cache.history_cursor]
    cache.history_count=0
    return Int(result.cycles)
end

CUDA.@device_function function gpu_set_graph_condition(handle::UInt64, value::UInt32)
    ccall("extern cudaGraphSetConditional", llvmcall, Cvoid,
        (UInt64, UInt32), handle, value)
    return nothing
end

function gpu_sor_kernel!(v, wx, ex, sy, nyc, b, pdphi, nx, ny, omega, color)
    i=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    j=(CUDA.blockIdx().y-1)*CUDA.blockDim().y+CUDA.threadIdx().y
    if i<=nx && j<=ny
        if ((i - 1) & 1) == ((j + color) & 1)
            pi, pj = i + 5, j + 3
            phi_calc = @fastmath (wx[i+1] * v[pi-1,pj] + ex[i+1] * v[pi+1,pj] +
                sy[j+1] * v[pi,pj-1] + nyc[j+1] * v[pi,pj+1] - b[i,j]) * pdphi[i+1,j+1]
            phi_old = v[pi,pj]
            phi_new = @fastmath phi_old + omega * (phi_calc - phi_old)
            v[pi,pj] = phi_new
            # Each side ghost has one owner: its matching edge cell. The side
            # ranges exclude corners, so x- and y-edge writes do not overlap.
            # The next color is a later kernel on the same stream and sees them.
            i == 1  && (v[5,pj] = phi_new)
            i == nx && (v[nx+6,pj] = phi_new)
            j == 1  && (v[pi,3] = phi_new)
            j == ny && (v[pi,ny+4] = phi_new)
        end
    end
    return
end

function gpu_boundary_kernel!(v, nx, ny)
    tid = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    if tid <= nx
        v[tid+5,3] = v[tid+5,4]
        v[tid+5,ny+4] = v[tid+5,ny+3]
    end
    if tid <= ny
        v[5,tid+3] = v[6,tid+3]
        v[nx+6,tid+3] = v[nx+5,tid+3]
    end
    return
end

@inline function gpu_residual_and_diag(v, wx, ex, sy, nyc, b, i, j)
    ii, jj = i + 5, j + 3
    w, e, south, north = wx[i+1], ex[i+1], sy[j+1], nyc[j+1]
    diag = w + e + south + north
    ri = @fastmath b[i,j] - (w*v[ii-1,jj] + e*v[ii+1,jj] +
        south*v[ii,jj-1] + north*v[ii,jj+1] - diag*v[ii,jj])
    return ri, diag
end

function gpu_residual_kernel!(partial_max, v, wx, ex, sy, nyc, b, nx, ny,
                              ::Val{CHECK_MAX}, p, p_ref) where {CHECK_MAX}
    i = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    j = (CUDA.blockIdx().y - 1) * CUDA.blockDim().y + CUDA.threadIdx().y
    local_max=0.0
    if i <= nx && j <= ny
        ri, diag = gpu_residual_and_diag(v,wx,ex,sy,nyc,b,i,j)
        if CHECK_MAX
            local_max=@fastmath abs(ri)/diag
        end
    end
    if CHECK_MAX
        shared=CUDA.CuStaticSharedArray(Float64,(CUDA_THREADS,))
        lane=(CUDA.threadIdx().y-1)*CUDA.blockDim().x+CUDA.threadIdx().x
        shared[lane]=local_max
        CUDA.sync_threads()
        offset=CUDA_THREADS÷2
        while offset>0
            if lane<=offset
                shared[lane]=max(shared[lane],shared[lane+offset])
            end
            CUDA.sync_threads()
            offset÷=2
        end
        if lane==1
            block=(CUDA.blockIdx().y-1)*CUDA.gridDim().x+CUDA.blockIdx().x
            partial_max[block]=shared[1]
            if CUDA.blockIdx().x==1 && CUDA.blockIdx().y==1
                p_ref[1]=p[6,4]+v[6,4]
            end
        end
    end
    return
end

function gpu_mg_control_init_kernel!(result, tolerance)
    if CUDA.blockIdx().x == 1 && CUDA.threadIdx().x == 1
        result[1] = GPUMGResult(0, Inf, Inf >= tolerance)
    end
    return
end

function gpu_residual_control_finalize_kernel!(result, partial_max, nblocks,
                                               conditional_handle, tolerance,
                                               max_cycles)
    tid=CUDA.threadIdx().x
    stride=CUDA.blockDim().x
    shared=CUDA.CuStaticSharedArray(Float64,(CUDA_THREADS,))
    local_max=0.0
    for i in tid:stride:nblocks
        local_max=max(local_max,partial_max[i])
    end
    shared[tid]=local_max
    CUDA.sync_threads()
    offset=stride÷2
    while offset>0
        if tid<=offset
            shared[tid]=max(shared[tid],shared[tid+offset])
        end
        CUDA.sync_threads()
        offset÷=2
    end
    if tid==1
        residual=shared[1]
        cycles=result[1].cycles+1
        result[1]=GPUMGResult(cycles,residual,residual>=tolerance)
        keep_running=cycles<max_cycles && !(residual<tolerance)
        gpu_set_graph_condition(conditional_handle,
            keep_running ? UInt32(1) : UInt32(0))
    end
    return
end

function gpu_pressure_reference_kernel!(p,p_ref,phi)
    if CUDA.blockIdx().x==1 && CUDA.threadIdx().x==1
        p_ref[1]=p[6,4]+phi[6,4]
    end
    return
end

function gpu_restrict_residual_zero_kernel!(coarse, coarse_v, fine_v,
                                            wx, ex, sy, nyc, b, nx, ny)
    i = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    j = (CUDA.blockIdx().y - 1) * CUDA.blockDim().y + CUDA.threadIdx().y
    if i <= nx + 9 && j <= ny + 5
        coarse_v[i,j] = 0.0
    end
    if i <= nx && j <= ny
        ii, jj = 2i - 1, 2j - 1
        r11, _ = gpu_residual_and_diag(fine_v,wx,ex,sy,nyc,b,ii,jj)
        r21, _ = gpu_residual_and_diag(fine_v,wx,ex,sy,nyc,b,ii+1,jj)
        r12, _ = gpu_residual_and_diag(fine_v,wx,ex,sy,nyc,b,ii,jj+1)
        r22, _ = gpu_residual_and_diag(fine_v,wx,ex,sy,nyc,b,ii+1,jj+1)
        coarse[i,j] = 0.25 * (r11 + r21 + r12 + r22)
    end
    return
end

function gpu_prolong_kernel!(fine, coarse, nx, ny, fine_nx, fine_ny)
    i = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    j = (CUDA.blockIdx().y - 1) * CUDA.blockDim().y + CUDA.threadIdx().y
    if i <= nx && j <= ny
        correction = coarse[i+5,j+3]
        fi, fj = 2i + 4, 2j + 2
        fine[fi,fj] += correction
        fine[fi+1,fj] += correction
        fine[fi,fj+1] += correction
        fine[fi+1,fj+1] += correction
        # Copy the updated edge values to their ghosts in the same owning
        # thread. This preserves the post-prolongation boundary condition
        # without a separate full boundary kernel launch.
        if i == 1
            fine[5,fj] = fine[fi,fj]
            fine[5,fj+1] = fine[fi,fj+1]
        end
        if i == nx
            fine[fine_nx+6,fj] = fine[fi+1,fj]
            fine[fine_nx+6,fj+1] = fine[fi+1,fj+1]
        end
        if j == 1
            fine[fi,3] = fine[fi,fj]
            fine[fi+1,3] = fine[fi+1,fj]
        end
        if j == ny
            fine[fi,fine_ny+4] = fine[fi,fj+1]
            fine[fi+1,fine_ny+4] = fine[fi+1,fj+1]
        end
    end
    return
end

function gpu_coarsen_coeffs_kernel!(wx,ex,sy,nyc,finewx,fineex,finesy,fineny,nx,ny)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=nx
        wx[tid+1]=0.25*(finewx[2tid]+finewx[2tid+1])
        ex[tid+1]=0.25*(fineex[2tid]+fineex[2tid+1])
    end
    if tid<=ny
        sy[tid+1]=0.25*(finesy[2tid]+finesy[2tid+1])
        nyc[tid+1]=0.25*(fineny[2tid]+fineny[2tid+1])
    end
    if tid==1
        wx[1]=0.25*(finewx[2]+finewx[3]); ex[1]=0.25*(fineex[2]+fineex[3])
        sy[1]=0.25*(finesy[2]+finesy[3]); nyc[1]=0.25*(fineny[2]+fineny[3])
    end
    return
end

function gpu_coarse_pdphi_kernel!(pdphi,wx,ex,sy,nyc,nx,ny)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=nx*ny
        i=mod(tid-1,nx)+1; j=div(tid-1,nx)+1
        pdphi[i+1,j+1]=inv(wx[i+1]+ex[i+1]+sy[j+1]+nyc[j+1])
    end
    return
end

const CUDA_THREADS = 256
@inline cuda_blocks(nx, ny) = cld(nx * ny, CUDA_THREADS)

# Julia arrays are column-major: map CUDA x lanes to the first array index so
# neighboring lanes access neighboring cells. Shrink blocks on the coarsest
# multigrid levels instead of launching 256 mostly idle threads.
@inline function cuda_tile_threads(nx,ny)
    tx=min(32,nextpow(2,min(nx,32)))
    ty=min(8,nextpow(2,min(ny,8)))
    return (tx,ty)
end
@inline function cuda_tile_blocks(nx,ny,threads=cuda_tile_threads(nx,ny))
    return (cld(nx,threads[1]),cld(ny,threads[2]))
end

function gpu_mg_boundary!(v, nx, ny)
    CUDA.@cuda threads=CUDA_THREADS blocks=cld(max(nx,ny),CUDA_THREADS) gpu_boundary_kernel!(v,nx,ny)
    return v
end

function gpu_mg_smooth!(L, sweeps, omega)
    threads=cuda_tile_threads(L.nx,L.ny)
    blocks=cuda_tile_blocks(L.nx,L.ny,threads)
    for _ in 1:sweeps, color in 0:1
        CUDA.@cuda threads=threads blocks=blocks gpu_sor_kernel!(
            L.v,L.wx,L.ex,L.sy,L.nyc,L.b,L.pdphi,L.nx,L.ny,omega,color)
    end
    return L.v
end

function gpu_mg_residual_launch!(L; check_max=true)
    threads=(32,8)
    blocks=(cld(L.nx,threads[1]),cld(L.ny,threads[2]))
    CUDA.@cuda threads=threads blocks=blocks gpu_residual_kernel!(
        L.rnorm,L.v,L.wx,L.ex,L.sy,L.nyc,L.b,L.nx,L.ny,Val(check_max),L.p,L.p_ref)
    return nothing
end

function gpu_mg_residual!(L; check_max=true)
    gpu_mg_residual_launch!(L;check_max)
    return check_max ? maximum(L.rnorm) : 0.0
end

function gpu_mg_vcycle!(levels, level, sweeps, omega)
    L = levels[level]
    if level == length(levels)
        gpu_mg_smooth!(L,16,omega)
        return
    end
    gpu_mg_smooth!(L,sweeps,omega)
    C = levels[level+1]
    threads=cuda_tile_threads(C.nx+9,C.ny+5)
    blocks=cuda_tile_blocks(C.nx+9,C.ny+5,threads)
    CUDA.@cuda threads=threads blocks=blocks gpu_restrict_residual_zero_kernel!(
        C.b,C.v,L.v,L.wx,L.ex,L.sy,L.nyc,L.b,C.nx,C.ny)
    gpu_mg_vcycle!(levels,level+1,sweeps,omega)
    threads=cuda_tile_threads(C.nx,C.ny)
    blocks=cuda_tile_blocks(C.nx,C.ny,threads)
    CUDA.@cuda threads=threads blocks=blocks gpu_prolong_kernel!(
        L.v,C.v,C.nx,C.ny,L.nx,L.ny)
    gpu_mg_smooth!(L,sweeps,omega)
    return
end

function gpu_mg_hierarchy(s, rhs)
    nx,ny=s.IG,s.JG
    wx,ex,sy,nyc=copy(s.D_W),copy(s.D_E),copy(s.D_S),copy(s.D_N)
    pdphi=copy(s.PDPHI); v=s.PHI; b=rhs
    gpu_mg_boundary!(v,nx,ny)
    first_level=(;nx,ny,wx,ex,sy,nyc,pdphi,v,b,
        rnorm=CUDA.zeros(Float64,cld(nx,32)*cld(ny,8)),p=s.P,p_ref=s.GPU_P_STN)
    levels = [first_level]
    while nx%2==0 && ny%2==0 && nx>=8 && ny>=8
        fine=levels[end]; nx÷=2; ny÷=2
        wx=CUDA.zeros(Float64,nx+1); ex=CUDA.zeros(Float64,nx+1)
        sy=CUDA.zeros(Float64,ny+1); nyc=CUDA.zeros(Float64,ny+1)
        CUDA.@cuda threads=CUDA_THREADS blocks=cld(max(nx,ny),CUDA_THREADS) gpu_coarsen_coeffs_kernel!(
            wx,ex,sy,nyc,fine.wx,fine.ex,fine.sy,fine.nyc,nx,ny)
        pdphi=CUDA.zeros(Float64,nx+1,ny+1)
        CUDA.@cuda threads=CUDA_THREADS blocks=cuda_blocks(nx,ny) gpu_coarse_pdphi_kernel!(
            pdphi,wx,ex,sy,nyc,nx,ny)
        v=CUDA.zeros(Float64,nx+9,ny+5); b=CUDA.zeros(Float64,nx,ny)
        push!(levels,(;nx,ny,wx,ex,sy,nyc,pdphi,v,b,
            rnorm=CUDA.zeros(Float64,cld(nx,32)*cld(ny,8)),p=s.P,p_ref=s.GPU_P_STN))
    end
    result=CUDA.CuArray{GPUMGResult}(undef,1)
    history_size=max(Int(s.NG),1)
    result_history=CUDA.CuArray{GPUMGResult}(undef,history_size)
    host_result=Vector{GPUMGResult}(undef,1)
    CUDA.pin(host_result)
    host_result_history=Vector{GPUMGResult}(undef,history_size)
    CUDA.pin(host_result_history)
    return GPUMultigridCache(levels,nothing,nothing,nothing,result,result_history,
        host_result,host_result_history,0,0,nothing)
end

@inline function gpu_mg_solve!(s, rhs, tolerance, max_cycles, sweeps, omega;
                               defer_result=false)
    cache = s.MG_CACHE[]
    if cache isa GPUMultigridCache
        return gpu_mg_solve_cached!(s,rhs,cache,tolerance,max_cycles,sweeps,omega;
            defer_result)
    end
    cache = gpu_mg_hierarchy(s,rhs)
    s.MG_CACHE[] = cache
    return gpu_mg_solve_cached!(s,rhs,cache,tolerance,max_cycles,sweeps,omega;
        defer_result)
end

function gpu_mg_build_conditional_graph!(cache::GPUMultigridCache, tolerance::Float64,
                                         max_cycles::Int64, sweeps::Int, omega::Float64)
    levels=cache.levels
    fine=first(levels)
    cuda=CUDA.CUDACore
    graph=CUDA.CuGraph()
    context=Base.unsafe_convert(cuda.CUcontext,CUDA.context())
    conditional_handle=Ref{cuda.CUgraphConditionalHandle}()
    default_condition=UInt32(max_cycles>0)
    cuda.cuGraphConditionalHandleCreate(conditional_handle,graph,context,
        default_condition,cuda.CU_GRAPH_COND_ASSIGN_DEFAULT)

    initialization_nodes=CUDA.capture!(graph) do
        CUDA.@cuda threads=1 blocks=1 gpu_mg_control_init_kernel!(
            cache.result,tolerance)
    end
    isempty(initialization_nodes) &&
        error("failed to capture GPU multigrid state initialization")

    params=Ref(cuda.CUgraphNodeParams(ntuple(_ -> UInt8(0),256)))
    params_ptr=Base.unsafe_convert(Ptr{cuda.CUgraphNodeParams},params)
    conditional_params=cuda.CUDA_CONDITIONAL_NODE_PARAMS(
        conditional_handle[],cuda.CU_GRAPH_COND_TYPE_WHILE,UInt32(1),
        C_NULL,context)
    unsafe_store!(getproperty(params_ptr,:type),cuda.CU_GRAPH_NODE_TYPE_CONDITIONAL)
    unsafe_store!(getproperty(params_ptr,:conditional),conditional_params)

    dependencies=cuda.CUgraphNode[node.handle for node in initialization_nodes]
    conditional_node=Ref{cuda.CUgraphNode}()
    GC.@preserve params dependencies begin
        cuda.cuGraphAddNode_v2(conditional_node,graph,pointer(dependencies),C_NULL,
            length(dependencies),params_ptr)
    end
    conditional_params=unsafe_load(getproperty(params_ptr,:conditional))
    conditional_params.phGraph_out == C_NULL &&
        error("CUDA did not provide the conditional graph body")
    body_graph=unsafe_load(conditional_params.phGraph_out)
    body_graph == C_NULL &&
        error("CUDA provided an empty conditional graph body")

    cycle_graph=CUDA.capture() do
        gpu_mg_vcycle!(levels,1,sweeps,omega)
        gpu_mg_residual_launch!(fine)
        CUDA.@cuda threads=CUDA_THREADS blocks=1 gpu_residual_control_finalize_kernel!(
            cache.result,fine.rnorm,length(fine.rnorm),conditional_handle[],
            tolerance,max_cycles)
    end
    body_node=Ref{cuda.CUgraphNode}()
    cuda.cuGraphAddChildGraphNode(body_node,body_graph,
        Ptr{cuda.CUgraphNode}(C_NULL),0,cycle_graph)

    cache.graph=graph
    cache.cycle_graph=cycle_graph
    cache.executable=CUDA.instantiate(graph)
    CUDA.upload(cache.executable)
    cache.graph_params=(tolerance,max_cycles,sweeps,omega)
    return nothing
end

function gpu_mg_solve_cached!(s, rhs, cache::GPUMultigridCache,
                              tolerance, max_cycles, sweeps, omega;
                              defer_result=false)
    levels = cache.levels
    fine = first(levels)
    fine.b === rhs || copy_device_to_device!(fine.b,rhs)
    params=(Float64(tolerance),Int64(max_cycles),Int(sweeps),Float64(omega))
    if cache.executable === nothing || !isequal(cache.graph_params,params)
        # Compile and initialize every operation before graph capture.  The warm-up
        # cycle is discarded so the numerical iteration count is unchanged.
        saved_phi=copy(fine.v)
        gpu_mg_vcycle!(levels,1,sweeps,omega)
        CUDA.synchronize()
        copyto!(fine.v,saved_phi)
        gpu_mg_boundary!(fine.v,fine.nx,fine.ny)
        CUDA.synchronize()
        cache.executable=nothing
        cache.graph=nothing
        cache.cycle_graph=nothing
        gpu_mg_build_conditional_graph!(cache,params...)
    end
    cache.executable()
    defer_result && return nothing
    copy_device_to_pinned_host!(cache.host_result,cache.result)
    result=cache.host_result[1]
    return Int(result.cycles),result.residual
end

function mg_solve!(s, rhs; tolerance=1.0e-4, max_cycles=10000, sweeps=2, omega=1.6)
    is_gpu_state(s) && return gpu_mg_solve!(s,rhs,tolerance,max_cycles,sweeps,omega)
    levels = s.MG_CACHE[]
    if levels === nothing
        levels = mg_hierarchy(s, rhs)
        s.MG_CACHE[] = levels
    else
        fine = first(levels)
        copyto!(fine.v, s.PHI)
        fine.b === rhs || copyto!(fine.b, rhs)
        mg_boundary!(fine.v, fine.nx, fine.ny)
    end
    return mg_solve_levels!(s, levels; tolerance, max_cycles, sweeps, omega)
end

function gpu_fs2_damp_kernel!(ut,x,ig,jg,xl)
    tid = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    if tid <= ig*jg
        i=mod(tid-1,ig)+1; j=div(tid-1,ig)+1
        if i > div(ig*11,12)
            damp=-tanh(4.5*(x[i+4]-xl))
            ut[i+1,j+1,1]=(ut[i+1,j+1,1]-1.0)*damp+1.0
            ut[i+1,j+1,2]=ut[i+1,j+1,2]*damp
        end
    end
    return
end

function gpu_rhs_kernel!(rhs,ut,pdx,pdy,ig,jg,dt)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=ig*jg
        i=mod(tid-1,ig)+1; j=div(tid-1,ig)+1
        if i==1
            ut[1,j+1,1]=1.0
            ut[1,j+1,2]=-ut[2,j+1,2]
        end
        if i==ig
            ut[ig+2,j+1,1]=ut[ig+1,j+1,1]
            ut[ig+2,j+1,2]=-ut[ig+1,j+1,2]
        end
        if j==1
            ut[i+1,1,1]=ut[i+1,2,1]
            ut[i+1,1,2]=0.0
            ut[i+1,jg+2,1]=ut[i+1,jg+1,1]
            ut[i+1,jg+1,2]=0.0
        end
        u_left=i==1 ? 1.0 : ut[i,j+1,1]
        v_top=j==jg ? 0.0 : ut[i+1,j+1,2]
        v_bottom=j==1 ? 0.0 : ut[i+1,j,2]
        rhs[i,j]=(1.0/dt)*((ut[i+1,j+1,1]-u_left)*pdx[i+1]+
            (v_top-v_bottom)*pdy[j+1])
    end
    return
end

function gpu_pressure_correct_kernel!(u,ut,p,phi,p_stn,pdxx,pdyy,ig,jg,dt,
                                      mg_result,result_history,history_slot)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=ig*jg
        i=mod(tid-1,ig)+1; j=div(tid-1,ig)+1
        reference=p_stn[1]
        u[i+1,j+1,1]=ut[i+1,j+1,1]-dt*(phi[i+6,j+3]-phi[i+5,j+3])*pdxx[i+2]
        u[i+1,j+1,2]=ut[i+1,j+1,2]-dt*(phi[i+5,j+4]-phi[i+5,j+3])*pdyy[j+2]
        p[i+5,j+3]=p[i+5,j+3]+phi[i+5,j+3]-reference
    end
    if tid==1 && history_slot>0
        result_history[history_slot]=mg_result[1]
    end
    return
end

function gpu_fs2!(s; defer_result=false)
    ig,jg,dt,xl=s.IG,s.JG,s.DT,s.XL
    CUDA.@cuda threads=CUDA_THREADS blocks=cuda_blocks(ig,jg) gpu_fs2_damp_kernel!(s.UT,s.X,ig,jg,xl)
    CUDA.@cuda threads=CUDA_THREADS blocks=cuda_blocks(ig,jg) gpu_rhs_kernel!(s.RHS,s.UT,s.PDX,s.PDY,ig,jg,dt)
    result=gpu_mg_solve!(s,s.RHS,Float64(1.0f-4),10000,2,1.6;
        defer_result)
    cycles=0
    if !defer_result
        cycles,residual=result
        if residual>=1.0e-4
            @warn "multigrid pressure solve reached cycle limit" cycles residual
        end
    end
    cache=s.MG_CACHE[]::GPUMultigridCache
    history_slot=defer_result ? gpu_queue_run_result!(cache) : 0
    CUDA.@cuda threads=CUDA_THREADS blocks=cuda_blocks(ig,jg) gpu_pressure_correct_kernel!(
        s.U,s.UT,s.P,s.PHI,s.GPU_P_STN,s.PDXX,s.PDYY,ig,jg,dt,
        cache.result,cache.result_history,history_slot)
    defer_result && return nothing
    return cycles
end

function fs2!(s)
    is_gpu_state(s) && return gpu_fs2!(s)
    ig, jg, dt, xl = s.IG, s.JG, s.DT, s.XL
    u, ut, p, phi, x = s.U, s.UT, s.P, s.PHI, s.X
    pdx, pdy, pdxx, pdyy, pdphi = s.PDX, s.PDY, s.PDXX, s.PDYY, s.PDPHI
    d_w, d_e, d_s, d_n = s.D_W, s.D_E, s.D_S, s.D_N
    rhs = s.RHS

    igf = 12

    # outflow damping zone
    @batch for j in 1:jg
        @inbounds for i in (div(ig * (igf - 1), igf) + 1):ig
            damp = -tanh(4.5 * (x[i + 4] - xl))
            ut[i + 1, j + 1, 1] = (ut[i + 1, j + 1, 1] - 1.0) * damp + 1.0
            ut[i + 1, j + 1, 2] = ut[i + 1, j + 1, 2] * damp
        end
    end

    for i in 1:ig
        ut[i + 1, 0 + 1, 1] = ut[i + 1, 1 + 1, 1]
        ut[i + 1, jg + 1 + 1, 1] = ut[i + 1, jg + 1, 1]
        ut[i + 1, 0 + 1, 2] = 0.0
        ut[i + 1, jg + 1, 2] = 0.0
    end
    for j in 1:jg
        ut[0 + 1, j + 1, 1] = 1.0
        ut[ig + 1 + 1, j + 1, 1] = ut[ig + 1, j + 1, 1]
        ut[0 + 1, j + 1, 2] = -ut[1 + 1, j + 1, 2]
        ut[ig + 1 + 1, j + 1, 2] = -ut[ig + 1, j + 1, 2]
    end

    pdt = 1.0 / dt
    omg = 1.6
    eps = Float64(1.0f-4)
    @batch for j in 1:jg
        @inbounds @simd for i in 1:ig
            rhs[i, j] = pdt * ((ut[i + 1, j + 1, 1] - ut[i - 1 + 1, j + 1, 1]) * pdx[i + 1] +
                (ut[i + 1, j + 1, 2] - ut[i + 1, j - 1 + 1, 2]) * pdy[j + 1])
        end
    end

    ncount_final, residual = mg_solve!(s, rhs; tolerance=eps, omega=omg)
    if residual >= eps
        @warn "multigrid pressure solve reached cycle limit" cycles=ncount_final residual
    end

    ncount = ncount_final

    p_stn = p[1 + 5, 1 + 3] + phi[1 + 5, 1 + 3]
    @batch for j in 1:jg
        @inbounds for i in 1:ig
            u[i + 1, j + 1, 1] = ut[i + 1, j + 1, 1] - dt * (phi[i + 1 + 5, j + 3] - phi[i + 5, j + 3]) * pdxx[i + 1 + 1]
            u[i + 1, j + 1, 2] = ut[i + 1, j + 1, 2] - dt * (phi[i + 5, j + 1 + 3] - phi[i + 5, j + 3]) * pdyy[j + 1 + 1]
            p[i + 5, j + 3] = p[i + 5, j + 3] + phi[i + 5, j + 3] - p_stn
        end
    end

    return ncount
end

function fs2_for_run!(s)
    is_gpu_state(s) && return gpu_fs2!(s;defer_result=true)
    return fs2!(s)
end

function field_cache!(s)
    cache = s.HOST_CACHE[]
    if cache === nothing
        cache = Dict{Symbol,Any}()
        s.HOST_CACHE[] = cache
    end
    return cache
end

function field_buffer!(cache, key::Symbol, ::Type{T}, dims::Tuple) where T
    buffer = get!(cache, key) do
        Array{T}(undef, dims)
    end
    size(buffer) == dims || (buffer = cache[key] = Array{T}(undef, dims))
    return buffer
end

mutable struct FieldWriteSlot
    p::Matrix{Float64}
    uc::Matrix{Float64}
    vc::Matrix{Float64}
    num::Int
    time::Float64
    has_time::Bool
end

mutable struct AsyncFieldWriter
    path::String
    jobs::Channel{FieldWriteSlot}
    free::Channel{FieldWriteSlot}
    slots::Vector{FieldWriteSlot}
    task::Task
    failure::Base.RefValue{Any}
    closed::Bool
end

function write_field_slot(file, slot::FieldWriteSlot)
    step_name = @sprintf("%06d", slot.num)
    steps = file["steps"]
    try
        # run_simulation creates a new file before starting the writer, so
        # each step is unique. Avoid a redundant link lookup for every frame.
        step = HDF5.create_group(steps, step_name)
        try
            HDF5.write(step, "p", slot.p)
            HDF5.write(step, "uc", slot.uc)
            HDF5.write(step, "vc", slot.vc)
            slot.has_time && (HDF5.attributes(step)["time"] = slot.time)
        finally
            close(step)
        end
    finally
        close(steps)
    end
    return nothing
end

function AsyncFieldWriter(path::AbstractString, ig::Int, jg::Int)
    slots = [FieldWriteSlot(zeros(Float64, ig, jg), zeros(Float64, ig, jg),
        zeros(Float64, ig, jg), 0, 0.0, false) for _ in 1:2]
    jobs = Channel{FieldWriteSlot}(length(slots))
    free = Channel{FieldWriteSlot}(length(slots))
    foreach(slot -> put!(free, slot), slots)
    failure = Ref{Any}(nothing)
    task = Threads.@spawn begin
        try
            HDF5.h5open(String(path), "r+") do file
                for slot in jobs
                    try
                        failure[] === nothing && write_field_slot(file, slot)
                    catch err
                        failure[] = (err, catch_backtrace())
                    finally
                        put!(free, slot)
                    end
                end
            end
        catch err
            failure[] = (err, catch_backtrace())
            for slot in jobs
                put!(free, slot)
            end
        end
    end
    return AsyncFieldWriter(String(path), jobs, free, slots, task, failure, false)
end

function enqueue_field_write!(writer::AsyncFieldWriter, packed::Vector{Float64},
                              num::Integer, time, ig::Int, jg::Int)
    writer.failure[] === nothing || throw(writer.failure[][1])
    slot = take!(writer.free)
    n = ig * jg
    copyto!(vec(slot.p), 1, packed, 1, n)
    copyto!(vec(slot.uc), 1, packed, n + 1, n)
    copyto!(vec(slot.vc), 1, packed, 2n + 1, n)
    slot.num = num
    slot.has_time = time !== nothing
    slot.has_time && (slot.time = Float64(time))
    put!(writer.jobs, slot)
    return nothing
end

function finish_field_writer!(writer::AsyncFieldWriter)
    writer.closed && return nothing
    close(writer.jobs)
    wait(writer.task)
    writer.closed = true
    failure = writer.failure[]
    failure === nothing || Base.throw(failure[1])
    return nothing
end

function initialize_field_file(s; path="TEXTDATA/fields.h5")
    data = is_gpu_state(s) ? host_state(s, (:XX, :YY, :BETA)) : s
    ig, jg = s.IG, s.JG
    cache = field_cache!(s)
    xx = field_buffer!(cache, :HDF5_XX, Float64, (ig,))
    yy = field_buffer!(cache, :HDF5_YY, Float64, (jg,))
    beta_x = field_buffer!(cache, :HDF5_BETA_X, Float64, (ig, jg))
    beta_y = field_buffer!(cache, :HDF5_BETA_Y, Float64, (ig, jg))
    copyto!(xx, @view data.XX[5:(ig + 4)])
    copyto!(yy, @view data.YY[5:(jg + 4)])
    @inbounds for j in 1:jg, i in 1:ig
        beta_x[i, j] = (data.BETA[i + 1, j + 1, 1] + data.BETA[i, j + 1, 1]) * 0.5
        beta_y[i, j] = (data.BETA[i + 1, j + 1, 2] + data.BETA[i + 1, j, 2]) * 0.5
    end
    mkpath(dirname(path))
    HDF5.h5open(path, "w") do file
        grid = HDF5.create_group(file, "grid")
        HDF5.write(grid, "xx", xx)
        HDF5.write(grid, "yy", yy)
        HDF5.write(grid, "beta_x", beta_x)
        HDF5.write(grid, "beta_y", beta_y)
        HDF5.create_group(file, "steps")
    end
    return path
end

# Pack the three saved fields into one contiguous device allocation.
function gpu_pack_fields_kernel!(packed, u, pressure, ig, jg)
    tid = (CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x
    n = ig * jg
    if tid <= n
        i = mod(tid - 1, ig) + 1
        j = div(tid - 1, ig) + 1
        uc = (u[i + 1, j + 1, 1] + u[i, j + 1, 1]) * 0.5
        vc = (u[i + 1, j + 1, 2] + u[i + 1, j, 2]) * 0.5
        @inbounds begin
            packed[tid] = pressure[i + 5, j + 3]
            packed[n + tid] = uc
            packed[2n + tid] = vc
        end
    end
    return
end

function write_puv(s, num, time=nothing; path="TEXTDATA/fields.h5", writer=nothing)
    isfile(path) || initialize_field_file(s; path)
    ig, jg = s.IG, s.JG
    cache = field_cache!(s)
    if is_gpu_state(s)
        packed = get!(cache, :HDF5_PACKED_DEVICE) do
            CUDA.zeros(Float64, 3 * ig * jg)
        end
        length(packed) == 3 * ig * jg || (packed = cache[:HDF5_PACKED_DEVICE] = CUDA.zeros(Float64, 3 * ig * jg))
        CUDA.@cuda threads=CUDA_THREADS blocks=cld(ig * jg, CUDA_THREADS) gpu_pack_fields_kernel!(
            packed, s.U, s.P, ig, jg)
        host_packed = cached_pinned_vector!(cache, :HDF5_PACKED_PINNED, Float64, 3 * ig * jg)
        copy_device_to_pinned_host!(host_packed, packed)
        p = field_buffer!(cache, :HDF5_P, Float64, (ig, jg))
        uc = field_buffer!(cache, :HDF5_UC, Float64, (ig, jg))
        vc = field_buffer!(cache, :HDF5_VC, Float64, (ig, jg))
        n = ig * jg
        copyto!(vec(p), 1, host_packed, 1, n)
        copyto!(vec(uc), 1, host_packed, n + 1, n)
        copyto!(vec(vc), 1, host_packed, 2n + 1, n)
    else
        if writer !== nothing
            packed = field_buffer!(cache, :HDF5_PACKED_HOST, Float64, (3 * ig * jg,))
            u, pressure = s.U, s.P
            n = ig * jg
            @inbounds for j in 1:jg, i in 1:ig
                k = i + (j - 1) * ig
                packed[k] = pressure[i + 5, j + 3]
                packed[n + k] = (u[i + 1, j + 1, 1] + u[i, j + 1, 1]) * 0.5
                packed[2n + k] = (u[i + 1, j + 1, 2] + u[i + 1, j, 2]) * 0.5
            end
            enqueue_field_write!(writer, packed, num, time, ig, jg)
            return nothing
        end
        p = field_buffer!(cache, :HDF5_P, Float64, (ig, jg))
        uc = field_buffer!(cache, :HDF5_UC, Float64, (ig, jg))
        vc = field_buffer!(cache, :HDF5_VC, Float64, (ig, jg))
        u, pressure = s.U, s.P
        @inbounds for j in 1:jg, i in 1:ig
            uc[i, j] = (u[i + 1, j + 1, 1] + u[i, j + 1, 1]) * 0.5
            vc[i, j] = (u[i + 1, j + 1, 2] + u[i + 1, j, 2]) * 0.5
            p[i, j] = pressure[i + 5, j + 3]
        end
    end
    step_name = @sprintf("%06d", num)
    HDF5.h5open(path, "r+") do file
        steps = file["steps"]
        haskey(steps, step_name) && HDF5.delete_object(steps, step_name)
        step = HDF5.create_group(steps, step_name)
        HDF5.write(step, "p", p)
        HDF5.write(step, "uc", uc)
        HDF5.write(step, "vc", vc)
        time === nothing || (HDF5.attributes(step)["time"] = Float64(time))
    end
    return nothing
end

# ----------------------------------------------------------------------
# UBC : boundary conditions, DIV / CFL / mean U, C_L, C_D
# ----------------------------------------------------------------------
function gpu_ubc_boundary_kernel!(u,p,ig,jg)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=ig
        i=tid+1
        u[i,1,1]=u[i,2,1]; u[i,jg+2,1]=u[i,jg+1,1]
        u[i,1,2]=0.0; u[i,jg+1,2]=0.0
    end
    if tid<=jg
        j=tid+1
        u[1,j,1]=1.0; u[ig+2,j,1]=u[ig+1,j,1]
        u[1,j,2]=-u[2,j,2]; u[ig+2,j,2]=-u[ig+1,j,2]
    end
    if tid<=ig+7
        i=tid+1
        p[i,3]=p[i,4]
        p[i,jg+4]=p[i,jg+3]
    end
    if tid<=jg
        j=tid
        p[5,j+3]=p[6,j+3]
        p[ig+6,j+3]=p[ig+5,j+3]
    end
    return
end

function gpu_diag_force_kernel!(divs,cfls,usums,lifts,drags,u,p,beta,pdx,pdy,dx,dy,ig,jg,dt)
    tid=(CUDA.blockIdx().x-1)*CUDA.blockDim().x+CUDA.threadIdx().x
    if tid<=ig*jg
        i=mod(tid-1,ig)+1; j=div(tid-1,ig)+1
        du=u[i+1,j+1,1]-u[i,j+1,1]; dv=u[i+1,j+1,2]-u[i+1,j,2]
        q=du*pdx[i+1]+dv*pdy[j+1]
        divvalue=abs(q)
        cflvalue=(abs(u[i+1,j+1,1]+u[i,j+1,1])*pdx[i+1]+
            abs(u[i+1,j+1,2]+u[i+1,j,2])*pdy[j+1])*0.5*dt
        divs[i,j]=divvalue; cfls[i,j]=cflvalue
        usums[i,j]=u[i+1,j+1,1]*dy[j+4]
    end
    if tid<=ig
        i=tid
        ptop=0.0; pbtm=0.0
        for j in 2:jg
            change=beta[i+1,j+1,2]-beta[i+1,j,2]
            change>=0.50 && (ptop=p[i+5,j+4])
            change<=-0.50 && (pbtm=p[i+5,j+1])
        end
        lifts[i]=dx[i+4]*(pbtm-ptop)
    end
    if tid<=jg
        j=tid
        ptop=0.0; pbtm=0.0
        for i in 2:ig
            change=beta[i+1,j+1,1]-beta[i,j+1,1]
            change>=0.5 && (ptop=p[i+8,j+3])
            change<=-0.5 && (pbtm=p[i+1,j+3])
        end
        drags[j]=dy[j+4]*(pbtm-ptop)
    end
    return
end

function gpu_ubc_reduce_kernel!(stats,divs,cfls,usums,lifts,drags,ncells,ig,jg)
    tid=CUDA.threadIdx().x
    stride=CUDA.blockDim().x
    shared=CUDA.CuStaticSharedArray(Float64,(CUDA_THREADS,5))
    dmax=0.0; cmax=0.0; usum=0.0; lift=0.0; drag=0.0
    for k in tid:stride:ncells
        dmax=max(dmax,divs[k]); cmax=max(cmax,cfls[k]); usum+=usums[k]
    end
    for i in tid:stride:ig
        lift+=lifts[i]
    end
    for j in tid:stride:jg
        drag+=drags[j]
    end
    shared[tid,1]=dmax; shared[tid,2]=cmax; shared[tid,3]=usum
    shared[tid,4]=lift; shared[tid,5]=drag
    CUDA.sync_threads()
    offset=stride÷2
    while offset>0
        if tid<=offset
            shared[tid,1]=max(shared[tid,1],shared[tid+offset,1])
            shared[tid,2]=max(shared[tid,2],shared[tid+offset,2])
            @inbounds for k in 3:5
                shared[tid,k]+=shared[tid+offset,k]
            end
        end
        CUDA.sync_threads()
        offset÷=2
    end
    if tid==1
        @inbounds for k in 1:5
            stats[k]=shared[1,k]
        end
    end
    return
end

function gpu_ubc!(s,num; diagnostics=true, field_time=nothing, field_writer=nothing)
    ig,jg,dt,yl=s.IG,s.JG,s.DT,s.YL
    CUDA.@cuda threads=CUDA_THREADS blocks=cld(max(ig+7,jg),CUDA_THREADS) gpu_ubc_boundary_kernel!(s.U,s.P,ig,jg)
    if num % s.FIELD_NG == 0
        write_puv(s, num, field_time; writer=field_writer)
    end
    diagnostics || return nothing
    CUDA.@cuda threads=CUDA_THREADS blocks=cuda_blocks(ig,jg) gpu_diag_force_kernel!(
        s.GPU_DIV,s.GPU_CFL,s.GPU_USUM,s.GPU_LIFT,s.GPU_DRAG,
        s.U,s.P,s.BETA,s.PDX,s.PDY,s.DX,s.DY,ig,jg,dt)
    CUDA.@cuda threads=CUDA_THREADS blocks=1 gpu_ubc_reduce_kernel!(
        s.GPU_STATS,s.GPU_DIV,s.GPU_CFL,s.GPU_USUM,s.GPU_LIFT,s.GPU_DRAG,ig*jg,ig,jg)
    cache=s.HOST_CACHE[]::Union{Nothing,Dict{Symbol,Any}}
    if cache===nothing
        cache=Dict{Symbol,Any}()
        s.HOST_CACHE[]=cache
    end
    host_stats=cached_pinned_vector!(cache,:GPU_STATS_PINNED,Float64,5)
    mg_cache=s.MG_CACHE[]
    if mg_cache isa GPUMultigridCache && mg_cache.history_count>0
        copy_device_to_pinned_host_async!(
            mg_cache.host_result_history,mg_cache.result_history)
    end
    copy_device_to_pinned_host!(host_stats,s.GPU_STATS)
    div=host_stats[1]; cfl=host_stats[2]; usum=host_stats[3]/ig/yl
    cl=2.0*host_stats[4]; cd=2.0*host_stats[5]
    return div,cfl,usum,cl,cd
end

function ubc!(s, num; field_time=nothing, field_writer=nothing)
    is_gpu_state(s) && return gpu_ubc!(s,num; field_time)
    ig, jg, dt, yl = s.IG, s.JG, s.DT, s.YL
    u, p, beta, pdx, pdy, dx, dy = s.U, s.P, s.BETA, s.PDX, s.PDY, s.DX, s.DY

    for i in 1:ig
        u[i + 1, 0 + 1, 1] = u[i + 1, 1 + 1, 1]
        u[i + 1, jg + 1 + 1, 1] = u[i + 1, jg + 1, 1]
        u[i + 1, 0 + 1, 2] = 0.0
        u[i + 1, jg + 1, 2] = 0.0
    end
    for j in 1:jg
        u[0 + 1, j + 1, 1] = 1.0
        u[ig + 1 + 1, j + 1, 1] = u[ig + 1, j + 1, 1]
        u[0 + 1, j + 1, 2] = -u[1 + 1, j + 1, 2]
        u[ig + 1 + 1, j + 1, 2] = -u[ig + 1, j + 1, 2]
    end
    for i in -3:(ig + 3)
        p[i + 5, 0 + 3] = p[i + 5, 1 + 3]
        p[i + 5, jg + 1 + 3] = p[i + 5, jg + 3]
    end
    for j in 1:jg
        p[0 + 5, j + 3] = p[1 + 5, j + 3]
        p[ig + 1 + 5, j + 3] = p[ig + 5, j + 3]
    end

    div = 0.0
    cfl = 0.0
    usum = 0.0
    for j in 1:jg, i in 1:ig
        qqqq = (u[i + 1, j + 1, 1] - u[i - 1 + 1, j + 1, 1]) * pdx[i + 1] + (u[i + 1, j + 1, 2] - u[i + 1, j - 1 + 1, 2]) * pdy[j + 1]
        qqq = abs(qqqq)
        if qqq > div
            div = qqq
        end
        cfll = (abs(u[i + 1, j + 1, 1] + u[i - 1 + 1, j + 1, 1]) * pdx[i + 1] +
            abs(u[i + 1, j + 1, 2] + u[i + 1, j - 1 + 1, 2]) * pdy[j + 1]) * 0.5 * dt
        if cfll > cfl
            cfl = cfll
        end
        usum = usum + u[i + 1, j + 1, 1] * dy[j + 4]
    end
    usum = usum / Float64(ig) / yl

    if num % s.FIELD_NG == 0
        write_puv(s, num, field_time; writer=field_writer)
    end

    p_sum = 0.0
    for i in 1:ig
        p_top = 0.0
        p_btm = 0.0
        for j in 2:jg
            if beta[i + 1, j + 1, 2] - beta[i + 1, j - 1 + 1, 2] >= 0.50
                p_top = p[i + 5, j + 1 + 3]
            end
            if beta[i + 1, j + 1, 2] - beta[i + 1, j - 1 + 1, 2] <= -0.50
                p_btm = p[i + 5, j - 2 + 3]
            end
        end
        p_sum = p_sum + dx[i + 4] * (p_btm - p_top)
    end
    cl = p_sum * 2.0

    p_sum = 0.0
    for j in 1:jg
        p_top = 0.0
        p_btm = 0.0
        for i in 2:ig
            if beta[i + 1, j + 1, 1] - beta[i - 1 + 1, j + 1, 1] >= 0.5
                p_top = p[i + 3 + 5, j + 3]
            end
            if beta[i + 1, j + 1, 1] - beta[i - 1 + 1, j + 1, 1] <= -0.5
                p_btm = p[i - 4 + 5, j + 3]
            end
        end
        p_sum = p_sum + dy[j + 4] * (p_btm - p_top)
    end
    cd = p_sum * 2.0

    return div, cfl, usum, cl, cd
end

function ubc_for_run!(s, num, diagnostics; field_time=nothing, field_writer=nothing)
    if is_gpu_state(s)
        result = gpu_ubc!(s, num; diagnostics, field_time, field_writer)
        return result === nothing ? (0.0,0.0,0.0,0.0,0.0) : result
    end
    return ubc!(s, num; field_time, field_writer)
end

# ----------------------------------------------------------------------
# OUTPUT : TEXTDATA/output.dat
# ----------------------------------------------------------------------
function output(s, num, time; write_field=true)
    is_gpu_state(s) && return output(host_state(s,(:IG,:JG,:LY,:P,:BETA,:X,:DX,:XX,:DXX,
        :Y,:DY,:YY,:DYY,:NWING,:DT,:RE,:XL,:YL,:DEG,:U,:NG,:FIELD_NG,:HOST_CACHE)),num,time;write_field)
    ig, jg, ly = s.IG, s.JG, s.LY
    p, beta = s.P, s.BETA
    x, dx, xx, dxx = s.X, s.DX, s.XX, s.DXX
    y, dy, yy, dyy = s.Y, s.DY, s.YY, s.DYY

    if write_field && num % s.FIELD_NG == 0
        write_puv(s, num, time)
    end

    cmtd1 = "#======================================================"
    cmtd2 = "# SIMULATION OF FLOW PAST AN 2D AIRFOIL : " * rpad(s.NWING, 64)
    cmtd3 = "# STATISTICS IN VELOCITY FIELD"
    cprm1 = "# CALC.NUM.     CALC.TIME"
    cprm2 = "# NX  NY  TIMESTEP  REYNOLDS"
    cprm3 = "# X-LENGTH  Y-LENGTH AOA(DEG)"
    cprm4 = "# I X DX XX DXX"
    cprm5 = "# J Y DY YY DYY"
    cprm6 = "# X DX P(UPPER-SURFACE)  P(BOTTOM SURFACE)"
    cprm7 = "# Y DY P(DOWNSTREAM-SURFACE)  P(UPSTREAM SURFACE)"

    cl = 0.0
    cd = 0.0
    line_buffer = Vector{UInt8}(undef, 128)
    format_buffer = Vector{UInt8}(undef, 64)
    open("TEXTDATA/output.dat", "w") do f14
        println(f14, a71(cmtd1))
        println(f14, a71(cmtd2))
        println(f14, a71(cmtd1))
        println(f14, a71(cprm1))
        println(f14, @sprintf("%10d", num), fE(time, 18, 10))
        println(f14, a71(cprm2))
        println(f14, @sprintf("%4d%4d%11.6f%9.1f", ig, jg, s.DT, s.RE))
        println(f14, a71(cprm3))
        println(f14, @sprintf("%10.6f%10.6f%7.2f", s.XL, s.YL, s.DEG))
        println(f14, a71(cmtd3))

        println(f14, a71(cprm4))
        for i in 0:(ig + 1)
            position = append_fixed_int!(line_buffer, 1, i, 3)
            position = format_fE!(line_buffer, position, x[i + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, dx[i + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, xx[i + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, dxx[i + 4], 14, 6, format_buffer)
            line_buffer[position] = UInt8('\n')
            write_bytes(f14, line_buffer, 1, position)
        end

        println(f14, a71(cprm5))
        for j in 0:(ly + 1)
            position = append_fixed_int!(line_buffer, 1, j, 3)
            position = format_fE!(line_buffer, position, y[j + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, dy[j + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, yy[j + 4], 14, 6, format_buffer)
            position = format_fE!(line_buffer, position, dyy[j + 4], 14, 6, format_buffer)
            line_buffer[position] = UInt8('\n')
            write_bytes(f14, line_buffer, 1, position)
        end

        println(f14, a71(cprm6))
        p_sum = 0.0
        for i in 1:ig
            p_top = 0.0
            p_btm = 0.0
            for j in 2:jg
                if beta[i + 1, j + 1, 2] - beta[i + 1, j - 1 + 1, 2] >= 0.50
                    p_top = p[i + 5, j + 1 + 3]
                end
                if beta[i + 1, j + 1, 2] - beta[i + 1, j - 1 + 1, 2] <= -0.50
                    p_btm = p[i + 5, j - 2 + 3]
                end
            end
            if p_top != 0.0
                position = format_fE!(line_buffer, 1, x[i + 4], 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, dx[i + 4], 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, p_top, 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, p_btm, 14, 6, format_buffer)
                line_buffer[position] = UInt8('\n')
                write_bytes(f14, line_buffer, 1, position)
            end
            p_sum = p_sum + dx[i + 4] * (p_btm - p_top)
        end
        cl = p_sum * 2.0

        println(f14, a71(cprm7))
        p_sum = 0.0
        for j in 1:jg
            p_top = 0.0
            p_btm = 0.0
            for i in 2:ig
                if beta[i + 1, j + 1, 1] - beta[i - 1 + 1, j + 1, 1] >= 0.5
                    p_top = p[i + 3 + 5, j + 3]
                end
                if beta[i + 1, j + 1, 1] - beta[i - 1 + 1, j + 1, 1] <= -0.5
                    p_btm = p[i - 4 + 5, j + 3]
                end
            end
            if p_top != 0.0
                position = format_fE!(line_buffer, 1, y[j + 4], 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, dy[j + 4], 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, p_top, 14, 6, format_buffer)
                position = format_fE!(line_buffer, position, p_btm, 14, 6, format_buffer)
                line_buffer[position] = UInt8('\n')
                write_bytes(f14, line_buffer, 1, position)
            end
            p_sum = p_sum + dy[j + 4] * (p_btm - p_top)
        end
        cd = p_sum * 2.0
    end

    @printf(" C_L =%6.3f , C_D =%6.3f\n", cl, cd)
end

# ----------------------------------------------------------------------
# SEED DATA : restart files
# ----------------------------------------------------------------------
function seedout(s, num, time)
    is_gpu_state(s) && return seedout(host_state(s,(:IG,:JG,:XL,:YL,:DT,:RE,:U,:P,:CNX_OLD,:CNY_OLD)),num,time)
    format_buffer = Vector{UInt8}(undef, 64)
    output_buffer = Vector{UInt8}(undef, 8 * 1024)
    open("seed_u.dat", "w") do f31
        @printf(f31, "%d %.16e\n", num, time)
        @printf(f31, "%d %d %.16e %.16e %.16e %.16e\n", s.IG, s.JG, s.XL, s.YL, s.DT, s.RE)
        write_seed_values!(f31, s.U, output_buffer, format_buffer)
    end
    open("seed_p.dat", "w") do f32
        write_seed_values!(f32, s.P, output_buffer, format_buffer)
    end
    open("seed_old.dat", "w") do f33
        write_seed_values!(f33, s.CNX_OLD, output_buffer, format_buffer)
        write_seed_values!(f33, s.CNY_OLD, output_buffer, format_buffer)
    end
end

function seedin!(s)
    tokens(f) = split(read(f, String), r"[\s,]+"; keepempty=false)
    tu = tokens("seed_u.dat")
    num = parse(Int, tu[1])
    time = parse_f(tu[2])
    igd = parse(Int, tu[3])
    jgd = parse(Int, tu[4])
    xld = parse_f(tu[5])
    yld = parse_f(tu[6])
    dt = parse_f(tu[7])
    re = parse_f(tu[8])

    if igd != s.IG || jgd != s.JG
        println(" MESH DATA ERROR")
        return 1000, num, time, dt, re
    end
    if xld != s.XL || yld != s.YL
        println(" DOMAIN DATA ERROR")
        return 1000, num, time, dt, re
    end

    nu = length(s.U)
    copyto!(vec(s.U), parse_f.(tu[9:(8 + nu)]))
    copyto!(vec(s.P), parse_f.(tokens("seed_p.dat")[1:length(s.P)]))
    to = tokens("seed_old.dat")
    nx = length(s.CNX_OLD)
    ny = length(s.CNY_OLD)
    copyto!(vec(s.CNX_OLD), parse_f.(to[1:nx]))
    copyto!(vec(s.CNY_OLD), parse_f.(to[(nx + 1):(nx + ny)]))

    println(" READ VELOCITY-SEED DATA OK!")
    return 0, num, time, dt, re
end

# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
function run_simulation(setting_file::AbstractString="setting.dat")
    p = read_setting(setting_file)
    p.NG >= 1 || throw(ArgumentError("setting.dat must specify NG >= 1"))
    p.FIELD_NG >= 1 || throw(ArgumentError("setting.dat field-output interval must be >= 1"))
    s = allocate_sim(p)
    dt, nc, ng = s.DT, s.NC, s.NG

    num = 0
    time = 0.0
    avetim = 0.0

    ierr = calbeta!(s)
    ierr != 0 && return

    mkpath("TEXTDATA")
    initialize_field_file(s)
    field_writer = AsyncFieldWriter("TEXTDATA/fields.h5", s.IG, s.JG)
    try
        div, cfl, usum, cl, cd = ubc_for_run!(s, num, false;
            field_time=time, field_writer)

        num += 1
        time += dt
        avetim += dt

        num == 1 ? fs0!(s) : fs1!(s)
        ncount = fs2_for_run!(s)
        div, cfl, usum, cl, cd = ubc_for_run!(s, num, true;
            field_time=time, field_writer)
        is_gpu_state(s) &&
            (ncount=gpu_collect_run_results!(s;already_copied=true))

        open("TEXTDATA/time-series.dat", "w") do f1
            println(f1, TS_HEADER)
            println(TS_HEADER)
            line = ts_line(num, time, div, cfl, usum, cl, cd, ncount)
            println(f1, line)
            println(line)

            for nst in 2:nc
                num += 1
                time += dt
                avetim += dt

                fs1!(s)
                ncount = fs2_for_run!(s)
                log_diagnostics=num % ng == 0
                div, cfl, usum, cl, cd = ubc_for_run!(s, num, log_diagnostics;
                    field_time=time, field_writer)
                if log_diagnostics
                    is_gpu_state(s) &&
                        (ncount=gpu_collect_run_results!(s;already_copied=true))
                    line = ts_line(num, time, div, cfl, usum, cl, cd, ncount)
                    println(f1, line)
                    println(line)
                end
            end
        end

        is_gpu_state(s) && gpu_collect_run_results!(s)
        seedout(s, num, time)
        output(s, num, time; write_field=false)
    finally
        field_writer === nothing || finish_field_writer!(field_writer)
    end
    return nothing
end

main() = run_simulation()

end # module AirfoilSimulation

if abspath(PROGRAM_FILE) == @__FILE__
    AirfoilSimulation.main()
end
