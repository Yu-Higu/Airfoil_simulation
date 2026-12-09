module Visualization

using HDF5
using Plots

export available_steps, read_grid, read_field, read_time_series, derive_field,
       plot_field, plot_fields, plot_steps, plot_velocity, plot_streamlines, plot_time_series

function available_steps(path::AbstractString="TEXTDATA/fields.h5")
    return HDF5.h5open(path, "r") do file
        sort(filter(name -> occursin(r"^\d{6}$", name), collect(keys(file["steps"]))))
    end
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
    elseif name === :Cp
        density > 0 || throw(ArgumentError("density must be positive"))
        freestream_velocity != 0 || throw(ArgumentError("freestream_velocity must be nonzero"))
        return (fields.p .- reference_pressure) ./ (0.5 * density * freestream_velocity^2)
    elseif hasproperty(fields, name)
        return getproperty(fields, name)
    end
    throw(ArgumentError("unsupported or unavailable field: $name"))
end

function read_field(path::AbstractString, step::Integer, name::Symbol;
                    reference_pressure::Real=0.0, density::Real=1.0,
                    freestream_velocity::Real=1.0)
    return HDF5.h5open(path, "r") do file
        step_group = file["steps"][lpad(string(step), 6, '0')]
        grid = file["grid"]
        field_names = (:p, :uc, :vc, :vort)
        fields = (; (field => read(step_group[String(field)]) for field in field_names)...,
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
                          overlay_airfoil=true, kwargs...)
    plot = Plots.contourf(grid.xx, grid.yy, permutedims(values);
        levels, xlabel="x", ylabel="y", title, aspect_ratio=:equal,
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
                     output_dir::AbstractString=".", extension::AbstractString="png",
                     kwargs...)
    mkpath(output_dir)
    return Dict(field => plot_field(path, step, field;
        output_path=joinpath(output_dir, "$(field)_$(lpad(string(step), 6, '0')).$(extension)"),
        kwargs...) for field in fields)
end

function plot_steps(path::AbstractString, steps, field::Symbol;
                    output_dir::AbstractString=".", extension::AbstractString="png",
                    kwargs...)
    mkpath(output_dir)
    return Dict(step => plot_field(path, step, field;
        output_path=joinpath(output_dir, "$(field)_$(lpad(string(step), 6, '0')).$(extension)"),
        kwargs...) for step in steps)
end

function plot_velocity(path::AbstractString, step::Integer;
                       output_path::Union{Nothing,AbstractString}=nothing, stride::Integer=8)
    stride > 0 || throw(ArgumentError("stride must be positive"))
    grid = read_grid(path)
    uc = read_field(path, step, :uc)
    vc = read_field(path, step, :vc)
    speed = sqrt.(uc .^ 2 .+ vc .^ 2)
    plot = _plot_field_data(grid, speed, :speed)
    ix, iy = 1:stride:length(grid.xx), 1:stride:length(grid.yy)
    xcoords = repeat(reshape(grid.xx[ix], :, 1), 1, length(iy))
    ycoords = repeat(reshape(grid.yy[iy], 1, :), length(ix), 1)
    Plots.quiver!(plot, vec(xcoords), vec(ycoords);
        quiver=(vec(uc[ix, iy]), vec(vc[ix, iy])), color=:black, linewidth=0.5)
    output_path === nothing || Plots.savefig(plot, output_path)
    return plot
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

end
