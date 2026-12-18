module Visualization

using HDF5
using Plots

export available_steps, available_times, select_steps_by_time,
       read_grid, read_field, read_time_series, derive_field,
       plot_field, plot_fields, plot_steps, plot_steps_by_time,
       plot_velocity, plot_velocity_by_time,
       plot_vorticity_velocity, plot_vorticity_velocity_by_time,
       plot_streamlines, plot_streamlines_by_time,
       plot_time_series, plot_aerodynamic_coefficients

const DEFAULT_COLORMAP = :viridis
const DEFAULT_DIVERGING_COLORMAP = :RdBu

function _default_colormap(field::Symbol)
    return field in (:p, :Cp, :vort) ? Plots.cgrad(DEFAULT_DIVERGING_COLORMAP, rev=true) : DEFAULT_COLORMAP
end

function available_steps(path::AbstractString="TEXTDATA/fields.h5")
    return HDF5.h5open(path, "r") do file
        sort(filter(name -> occursin(r"^\d{6}$", name), collect(keys(file["steps"]))))
    end
end

function available_times(path::AbstractString="TEXTDATA/fields.h5";
                         time_series_path::AbstractString="TEXTDATA/time-series.dat")
    steps_str = available_steps(path)
    steps_int = parse.(Int, steps_str)
    times = HDF5.h5open(path, "r") do file
        steps_grp = file["steps"]
        map(steps_str) do s
            attrs = HDF5.attributes(steps_grp[s])
            haskey(attrs, "time") ? Float64(HDF5.read(attrs["time"])) : NaN
        end
    end
    if any(isnan, times) && isfile(time_series_path)
        ts = read_time_series(time_series_path)
        nn_to_time = Dict(round(Int, nn) => t for (nn, t) in zip(ts.nn, ts.time))
        for (i, s_int) in enumerate(steps_int)
            if isnan(times[i]) && haskey(nn_to_time, s_int)
                times[i] = nn_to_time[s_int]
            end
        end
    end
    return [(step=s_int, time=t) for (s_int, t) in zip(steps_int, times)]
end

function select_steps_by_time(path::AbstractString="TEXTDATA/fields.h5";
                              dt::Real=0.1,
                              t_start::Union{Nothing,Real}=nothing,
                              t_end::Union{Nothing,Real}=nothing,
                              time_series_path::AbstractString="TEXTDATA/time-series.dat")
    dt > 0 || throw(ArgumentError("dt must be positive"))
    entries = filter(e -> !isnan(e.time), available_times(path; time_series_path))
    isempty(entries) && return NamedTuple{(:step, :time),Tuple{Int,Float64}}[]

    t0 = t_start === nothing ? first(entries).time : Float64(t_start)
    t1 = t_end === nothing ? last(entries).time : Float64(t_end)
    t0 <= t1 || throw(ArgumentError("t_start must not exceed t_end"))

    selected = NamedTuple{(:step, :time),Tuple{Int,Float64}}[]
    seen_steps = Set{Int}()
    target = t0
    while target <= t1 + 1e-9 * dt
        idx = argmin([abs(e.time - target) for e in entries])
        chosen = entries[idx]
        if !(chosen.step in seen_steps)
            push!(selected, chosen)
            push!(seen_steps, chosen.step)
        end
        target += dt
    end
    return selected
end

function read_grid(path::AbstractString="TEXTDATA/fields.h5")
    return HDF5.h5open(path, "r") do file
        grid = file["grid"]
        (xx=read(grid["xx"]), yy=read(grid["yy"]),
         beta_x=read(grid["beta_x"]), beta_y=read(grid["beta_y"]))
    end
end

function derive_field(fields::NamedTuple, name::Symbol;
                      reference_pressure::Real=0.0, density::Real=1.0,
                      freestream_velocity::Real=1.0)
    if name === :speed
        return sqrt.(fields.uc .^ 2 .+ fields.vc .^ 2)
    elseif name === :vort
        return derive_vorticity(fields.uc, fields.vc, fields.xx, fields.yy)
    elseif name === :Cp
        density > 0 || throw(ArgumentError("density must be positive"))
        freestream_velocity != 0 || throw(ArgumentError("freestream_velocity must be nonzero"))
        return (fields.p .- reference_pressure) ./ (0.5 * density * freestream_velocity^2)
    elseif hasproperty(fields, name)
        return getproperty(fields, name)
    end
    throw(ArgumentError("unsupported or unavailable field: $name"))
end

function _coordinate_derivative!(out, values, coords, dim::Int)
    n = length(coords)
    n >= 2 || throw(ArgumentError("at least two grid coordinates are required"))
    if dim == 1
        @inbounds for j in axes(values, 2)
            out[1, j] = (values[2, j] - values[1, j]) / (coords[2] - coords[1])
            for i in 2:(n - 1)
                out[i, j] = (values[i + 1, j] - values[i - 1, j]) / (coords[i + 1] - coords[i - 1])
            end
            out[n, j] = (values[n, j] - values[n - 1, j]) / (coords[n] - coords[n - 1])
        end
    else
        @inbounds for i in axes(values, 1)
            out[i, 1] = (values[i, 2] - values[i, 1]) / (coords[2] - coords[1])
            for j in 2:(n - 1)
                out[i, j] = (values[i, j + 1] - values[i, j - 1]) / (coords[j + 1] - coords[j - 1])
            end
            out[i, n] = (values[i, n] - values[i, n - 1]) / (coords[n] - coords[n - 1])
        end
    end
    return out
end

function derive_vorticity(uc::AbstractMatrix, vc::AbstractMatrix,
                          xx::AbstractVector, yy::AbstractVector)
    size(uc) == size(vc) == (length(xx), length(yy)) ||
        throw(DimensionMismatch("velocity fields and grid coordinates must have matching dimensions"))
    du_dy = similar(uc, Float64)
    dv_dx = similar(vc, Float64)
    _coordinate_derivative!(du_dy, uc, yy, 2)
    _coordinate_derivative!(dv_dx, vc, xx, 1)
    return dv_dx .- du_dy
end

function read_field(path::AbstractString, step::Integer, name::Symbol;
                    reference_pressure::Real=0.0, density::Real=1.0,
                    freestream_velocity::Real=1.0)
    return HDF5.h5open(path, "r") do file
        step_group = file["steps"][lpad(string(step), 6, '0')]
        grid = file["grid"]
        field_names = (:p, :uc, :vc)
        fields = (; (field => read(step_group[String(field)]) for field in field_names)...,
                  xx=read(grid["xx"]), yy=read(grid["yy"]),
                  beta_x=read(grid["beta_x"]), beta_y=read(grid["beta_y"]))
        derive_field(fields, name; reference_pressure, density, freestream_velocity)
    end
end

function read_time_series(path::AbstractString="TEXTDATA/time-series.dat")
    columns = [Float64[] for _ in 1:9]
    widths = (6, 8, 10, 12, 12, 12, 9, 9, 8)
    for line in eachline(path)
        length(line) < sum(widths) && continue
        strip(line[1:widths[1]]) == "NN" && continue
        starts = cumsum((1, widths[1:end-1]...))
        values = [parse(Float64, strip(line[first:(first + width - 1)]))
                  for (first, width) in zip(starts, widths)]
        for i in eachindex(columns)
            push!(columns[i], values[i])
        end
    end
    names = (:nn, :num, :time, :div, :cfl, :mean_u, :cl, :cd, :ncount)
    return NamedTuple{names}(Tuple(columns))
end

function _plot_field_data(grid, values, field; title=string(field), levels=30,
                          overlay_airfoil=true, color=_default_colormap(field),
                          linecolor=:transparent, linewidth=0,
                          legend=false, colorbar=true, kwargs...)
    plot = Plots.contourf(grid.xx, grid.yy, permutedims(values);
        levels, xlabel="x", ylabel="y", title, aspect_ratio=:equal,
        color, linecolor, linewidth, legend, colorbar,
        colorbar_title=string(field), kwargs...)
    if overlay_airfoil
        Plots.contour!(plot, grid.xx, grid.yy, permutedims(grid.beta_x);
            levels=[0.5], color=:black, linewidth=1.2, label=false)
        Plots.contour!(plot, grid.xx, grid.yy, permutedims(grid.beta_y);
            levels=[0.5], color=:black, linewidth=1.2, label=false)
    end
    return plot
end

function plot_field(path::AbstractString, step::Integer, field::Symbol;
                    output_path::Union{Nothing,AbstractString}=nothing,
                    reference_pressure::Real=0.0, density::Real=1.0,
                    freestream_velocity::Real=1.0, kwargs...)
    grid = read_grid(path)
    values = read_field(path, step, field; reference_pressure, density, freestream_velocity)
    plot = _plot_field_data(grid, values, field; kwargs...)
    output_path === nothing || Plots.savefig(plot, output_path)
    return plot
end

function plot_fields(path::AbstractString, step::Integer, fields;
                     output_dir::AbstractString=joinpath("plots", "step_$(lpad(string(step), 6, '0'))"),
                     extension::AbstractString="png",
                     kwargs...)
    mkpath(output_dir)
    return Dict(field => plot_field(path, step, field;
        output_path=joinpath(output_dir, "$(field)_$(lpad(string(step), 6, '0')).$(extension)"),
        kwargs...) for field in fields)
end

function _quantile(sorted_vals::AbstractVector, q::Real)
    isempty(sorted_vals) && return NaN
    pos = 1 + q * (length(sorted_vals) - 1)
    lo = floor(Int, pos)
    hi = ceil(Int, pos)
    lo == hi && return Float64(sorted_vals[lo])
    t = pos - lo
    return (1 - t) * sorted_vals[lo] + t * sorted_vals[hi]
end

function _compute_clims(path::AbstractString, steps, field::Symbol;
                        reference_pressure::Real=0.0, density::Real=1.0,
                        freestream_velocity::Real=1.0)
    step_list = collect(steps)
    isempty(step_list) && return nothing
    # 初期の過渡的な異常値を避けるため、後半50%のステップを基準にする
    ref_steps = step_list[max(1, fld(length(step_list), 2) + 1):end]
    samples = Float64[]
    for step in ref_steps
        vals = read_field(path, step, field; reference_pressure, density, freestream_velocity)
        for v in vals
            isfinite(v) && push!(samples, Float64(v))
        end
    end
    isempty(samples) && return nothing
    sort!(samples)
    q_low = _quantile(samples, 0.05)
    q_high = _quantile(samples, 0.95)
    if field in (:p, :Cp, :vort)
        m = max(abs(q_low), abs(q_high))
        m = m > 0 ? m : 1e-6
        return (-m, m)
    end
    if q_low == q_high
        delta = max(abs(q_low) * 1e-6, 1e-6)
        return (q_low - delta, q_high + delta)
    end
    return (q_low, q_high)
end

function plot_steps(path::AbstractString, steps, field::Symbol;
                    output_dir::AbstractString=joinpath("plots", string(field)),
                    extension::AbstractString="png",
                    reference_pressure::Real=0.0, density::Real=1.0,
                    freestream_velocity::Real=1.0,
                    kwargs...)
    mkpath(output_dir)
    kw = Dict{Symbol,Any}(kwargs)
    if !haskey(kw, :clims) && !isempty(steps)
        clims = _compute_clims(path, steps, field; reference_pressure, density, freestream_velocity)
        if clims !== nothing
            kw[:clims] = clims
            haskey(kw, :levels) || (kw[:levels] = range(clims[1], clims[2], length=31))
        end
    end
    return Dict(step => plot_field(path, step, field;
        reference_pressure, density, freestream_velocity,
        output_path=joinpath(output_dir, "$(field)_$(lpad(string(step), 6, '0')).$(extension)"),
        kw...) for step in steps)
end

function plot_steps_by_time(path::AbstractString, field::Symbol=:p;
                            dt::Real=0.1,
                            t_start::Union{Nothing,Real}=nothing,
                            t_end::Union{Nothing,Real}=nothing,
                            output_dir::AbstractString=joinpath("plots", string(field)),
                            extension::AbstractString="png",
                            time_series_path::AbstractString="TEXTDATA/time-series.dat",
                            reference_pressure::Real=0.0, density::Real=1.0,
                            freestream_velocity::Real=1.0,
                            kwargs...)
    mkpath(output_dir)
    selected = select_steps_by_time(path; dt, t_start, t_end, time_series_path)
    kw = Dict{Symbol,Any}(kwargs)
    if !haskey(kw, :clims) && !isempty(selected)
        clims = _compute_clims(path, (e.step for e in selected), field;
                               reference_pressure, density, freestream_velocity)
        if clims !== nothing
            kw[:clims] = clims
            haskey(kw, :levels) || (kw[:levels] = range(clims[1], clims[2], length=31))
        end
    end
    return Dict(entry.step => plot_field(path, entry.step, field;
        reference_pressure, density, freestream_velocity,
        title="$(field) (t = $(round(entry.time; digits=3)) s)",
        output_path=joinpath(output_dir, "$(field)_t$(lpad(string(round(entry.time; digits=4)), 6, '0')).$(extension)"),
        kw...) for entry in selected)
end

function _sample_vector_indices(coords::AbstractVector, n::Integer)
    n > 0 || throw(ArgumentError("vector count must be positive"))
    len = length(coords)
    n >= len && return collect(1:len)
    return unique(round.(Int, range(1, len, length=n)))
end

function plot_velocity(path::AbstractString, step::Integer;
                       output_path::Union{Nothing,AbstractString}=nothing,
                       background::Symbol=:p,
                       nx::Integer=25, ny::Integer=12,
                       arrow_scale::Union{Nothing,Real}=nothing,
                       vector_color=:black, vector_linewidth::Real=0.5,
                       vector_alpha::Real=0.65,
                       reference_pressure::Real=0.0, density::Real=1.0,
                       freestream_velocity::Real=1.0,
                       kwargs...)
    grid = read_grid(path)
    bg_values = read_field(path, step, background; reference_pressure, density, freestream_velocity)
    uc = read_field(path, step, :uc)
    vc = read_field(path, step, :vc)
    plot = _plot_field_data(grid, bg_values, background; kwargs...)
    ix = _sample_vector_indices(grid.xx, nx)
    iy = _sample_vector_indices(grid.yy, ny)
    xcoords = repeat(reshape(grid.xx[ix], :, 1), 1, length(iy))
    ycoords = repeat(reshape(grid.yy[iy], 1, :), length(ix), 1)
    u_sub = vec(uc[ix, iy])
    v_sub = vec(vc[ix, iy])
    scale = if arrow_scale === nothing
        dx_sample = length(ix) > 1 ? (last(grid.xx) - first(grid.xx)) / (length(ix) - 1) : (last(grid.xx) - first(grid.xx))
        dy_sample = length(iy) > 1 ? (last(grid.yy) - first(grid.yy)) / (length(iy) - 1) : (last(grid.yy) - first(grid.yy))
        max_speed = maximum(hypot.(u_sub, v_sub))
        max_speed > 0 ? 1.5 * min(dx_sample, dy_sample) / max_speed : 1.0
    else
        Float64(arrow_scale)
    end
    Plots.quiver!(plot, vec(xcoords), vec(ycoords);
        quiver=(u_sub .* scale, v_sub .* scale),
        arrow=Plots.arrow(:open, :head, 0.015, 0.015),
        color=vector_color, linewidth=vector_linewidth,
        linealpha=vector_alpha, label=false)
    output_path === nothing || Plots.savefig(plot, output_path)
    return plot
end

function plot_velocity_by_time(path::AbstractString="TEXTDATA/fields.h5";
                               dt::Real=0.1,
                               t_start::Union{Nothing,Real}=nothing,
                               t_end::Union{Nothing,Real}=nothing,
                               background::Symbol=:p,
                               output_dir::AbstractString=joinpath("plots", "velocity_$(background)"),
                               extension::AbstractString="png",
                               time_series_path::AbstractString="TEXTDATA/time-series.dat",
                               reference_pressure::Real=0.0, density::Real=1.0,
                               freestream_velocity::Real=1.0,
                               kwargs...)
    mkpath(output_dir)
    selected = select_steps_by_time(path; dt, t_start, t_end, time_series_path)
    kw = Dict{Symbol,Any}(kwargs)
    if !haskey(kw, :clims) && !isempty(selected)
        clims = _compute_clims(path, (e.step for e in selected), background;
                               reference_pressure, density, freestream_velocity)
        if clims !== nothing
            kw[:clims] = clims
            haskey(kw, :levels) || (kw[:levels] = range(clims[1], clims[2], length=31))
        end
    end
    return Dict(entry.step => plot_velocity(path, entry.step;
        background, reference_pressure, density, freestream_velocity,
        title="$(background) + velocity (t = $(round(entry.time; digits=3)) s)",
        output_path=joinpath(output_dir, "velocity_$(background)_t$(lpad(string(round(entry.time; digits=4)), 6, '0')).$(extension)"),
        kw...) for entry in selected)
end

function plot_vorticity_velocity(path::AbstractString, step::Integer; kwargs...)
    return plot_velocity(path, step; background=:vort, kwargs...)
end

function plot_vorticity_velocity_by_time(path::AbstractString="TEXTDATA/fields.h5"; kwargs...)
    return plot_velocity_by_time(path; background=:vort, kwargs...)
end

function _velocity_at(xx, yy, uc, vc, x, y)
    (first(xx) <= x <= last(xx) && first(yy) <= y <= last(yy)) || return nothing
    i = clamp(searchsortedlast(xx, x), 1, length(xx) - 1)
    j = clamp(searchsortedlast(yy, y), 1, length(yy) - 1)
    tx = (x - xx[i]) / (xx[i + 1] - xx[i])
    ty = (y - yy[j]) / (yy[j + 1] - yy[j])
    function interpolate(field)
        (1 - tx) * (1 - ty) * field[i, j] +
        tx * (1 - ty) * field[i + 1, j] +
        (1 - tx) * ty * field[i, j + 1] +
        tx * ty * field[i + 1, j + 1]
    end
    return interpolate(uc), interpolate(vc)
end

function plot_streamlines(path::AbstractString, step::Integer;
                          output_path::Union{Nothing,AbstractString}=nothing,
                          seeds=nothing, nseeds::Integer=18, max_steps::Integer=1500)
    grid = read_grid(path)
    uc = read_field(path, step, :uc)
    vc = read_field(path, step, :vc)
    seeds === nothing && (seeds = [(first(grid.xx), y) for y in range(first(grid.yy), last(grid.yy), length=nseeds)])
    plot = _plot_field_data(grid, sqrt.(uc .^ 2 .+ vc .^ 2), :speed)
    step_length = 0.35 * min(minimum(diff(grid.xx)), minimum(diff(grid.yy)))
    for (x0, y0) in seeds
        xs, ys = Float64[x0], Float64[y0]
        x, y = x0, y0
        for _ in 1:max_steps
            velocity = _velocity_at(grid.xx, grid.yy, uc, vc, x, y)
            velocity === nothing && break
            u, v = velocity
            magnitude = hypot(u, v)
            magnitude > eps(Float64) || break
            x += step_length * u / magnitude
            y += step_length * v / magnitude
            push!(xs, x)
            push!(ys, y)
        end
        length(xs) > 1 && Plots.plot!(plot, xs, ys; color=:black, linewidth=0.8, label=false)
    end
    output_path === nothing || Plots.savefig(plot, output_path)
    return plot
end

function plot_streamlines_by_time(path::AbstractString="TEXTDATA/fields.h5";
                                  dt::Real=0.1,
                                  t_start::Union{Nothing,Real}=nothing,
                                  t_end::Union{Nothing,Real}=nothing,
                                  output_dir::AbstractString=joinpath("plots", "streamlines"),
                                  extension::AbstractString="png",
                                  time_series_path::AbstractString="TEXTDATA/time-series.dat",
                                  kwargs...)
    mkpath(output_dir)
    selected = select_steps_by_time(path; dt, t_start, t_end, time_series_path)
    return Dict(entry.step => plot_streamlines(path, entry.step;
        output_path=joinpath(output_dir, "streamlines_t$(lpad(string(round(entry.time; digits=4)), 6, '0')).$(extension)"),
        kwargs...) for entry in selected)
end

function plot_time_series(path::AbstractString="TEXTDATA/time-series.dat";
                          x::Symbol=:time, y::Symbol=:cl,
                          output_path::Union{Nothing,AbstractString}=nothing)
    data = read_time_series(path)
    hasproperty(data, x) || throw(ArgumentError("unknown x series: $x"))
    hasproperty(data, y) || throw(ArgumentError("unknown y series: $y"))
    plot = Plots.plot(getproperty(data, x), getproperty(data, y);
        xlabel=string(x), ylabel=string(y), label=string(y))
    output_path === nothing || Plots.savefig(plot, output_path)
    return plot
end

function plot_aerodynamic_coefficients(path::AbstractString="TEXTDATA/time-series.dat";
                                       t_start::Real=0.05,
                                       output_path::Union{Nothing,AbstractString}=joinpath("plots", "aerodynamic_coefficients.png"))
    data = read_time_series(path)
    mask = data.time .>= t_start
    t = data.time[mask]
    cl = data.cl[mask]
    cd = data.cd[mask]
    p1 = Plots.plot(t, cl; xlabel="", ylabel="C_L", label="C_L", color=:blue, linewidth=1.5)
    p2 = Plots.plot(t, cd; xlabel="time [s]", ylabel="C_D", label="C_D", color=:red, linewidth=1.5)
    plot = Plots.plot(p1, p2; layout=(2, 1), size=(800, 600))
    output_path === nothing || (mkpath(dirname(output_path)); Plots.savefig(plot, output_path))
    return plot
end

end
