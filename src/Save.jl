module Save
using HDF5
"""
    write_frame!(file, path, columns::NamedTuple, n, t)

Write one frame (e.g. path = "polar_particles/12") as an N_{12} × ncols matrix with `n` and `t` as
attributes. `columns` is a NamedTuple of equal-length vectors, one per quantity. Each column is
stored as one contiguous block, so a single column can be read without touching the others.
Column names, and which columns are integers, are stored once per group in "<group>_colnames".
"""
function write_frame!(file, path, columns::NamedTuple, n, t)
    names = [string(name) for name in keys(columns)]
    info = dirname(path) * "_colnames"                       
    if haskey(file, info)
        read(file[info]) == names || error("JAMS: $path has different columns than earlier frames in $(dirname(path))")
    else
        file[info] = names
        attrs(file[info])["integer"] = [Int(eltype(c) <: Integer) for c in values(columns)]
    end
    N = length(first(columns))
    all(c -> length(c) == N, values(columns)) ||
    error("JAMS: all columns in $path need one value per row; lengths: $(map(length, columns))")
    data = Matrix{Float64}(undef, N, length(columns))
    for (j, c) in enumerate(values(columns))
        data[:, j] .= c
    end
    write_frame!(file, path, data, n, t)
end

"""
    write_frame!(file, path, data::AbstractArray, n, t)

Write one frame of array data (e.g. a field grid) as dataset `path`, with `n` and `t` as attributes.
"""
function write_frame!(file, path, data::AbstractArray, n, t)
    file[path] = data
    d = file[path]
    attrs(d)["n"] = n
    attrs(d)["t"] = t
    close(d)
end

function read_frame(file, path, wanted::Symbol...)
    info = file[dirname(path) * "_colnames"]
    names = Symbol.(read(info))
    isint = read_attribute(info, "integer") .== 1
    d = file[path]
    data = isempty(wanted) ? read(d) : nothing    
    wanted = isempty(wanted) ? Tuple(names) : wanted
    cols = map(wanted) do name
        j = findfirst(==(name), names)
        j === nothing && error("JAMS: column $name not in $path; available: $(join(names, ", "))")
        c = data === nothing ? d[:, j] : data[:, j]
        isint[j] ? Int.(c) : c
    end
    close(d)
    if length(cols)==1
        return cols[1]
    else
    return NamedTuple{wanted}(cols)
    end
end

"""
    polar_particle!(file, current_particle_state, current_field_state, n, Tsave, t, framecounter)

Save function for [`Particles.Polar`](@ref JAMS.Particles.Polar)-like particles. Pass it to
[`Euler_integrator`](@ref JAMS.Euler_integrator) as `save_functions=(Save.polar_particle!,)`. Every saved frame,
it writes these datasets to the frame's HDF5 group:

- `n`, `t`: step number and time
- `id`, `type`, `R`
- `x`, `y`, `z`: position
- `xuw`, `yuw`, `zuw`: unwrapped position
- `vx`, `vy`, `vz`: velocity
- `px`, `py`, `pz`: polarity
- `qx`, `qy`, `qz`: angular velocity

Each dataset has one entry per particle, in the order of the particle state.
"""
function polar_particle!(file, current_particle_state, current_field_state, n, Tsave, t, framecounter)
    write_frame!(file, "frames/particles/$framecounter", (
        id   = [p_i.id   for p_i in current_particle_state],
        type = [p_i.type for p_i in current_particle_state],
        R    = [p_i.R    for p_i in current_particle_state],

        x    = [p_i.x[1] for p_i in current_particle_state],
        y    = [p_i.x[2] for p_i in current_particle_state],
        z    = [p_i.x[3] for p_i in current_particle_state],

        xuw    = [p_i.xuw[1] for p_i in current_particle_state],
        yuw    = [p_i.xuw[2] for p_i in current_particle_state],
        zuw    = [p_i.xuw[3] for p_i in current_particle_state],

        vx    = [p_i.v[1] for p_i in current_particle_state],
        vy    = [p_i.v[2] for p_i in current_particle_state],
        vz    = [p_i.v[3] for p_i in current_particle_state],

        px    = [p_i.p[1] for p_i in current_particle_state],
        py    = [p_i.p[2] for p_i in current_particle_state],
        pz    = [p_i.p[3] for p_i in current_particle_state],

        qx    = [p_i.q[1] for p_i in current_particle_state],
        qy    = [p_i.q[2] for p_i in current_particle_state],
        qz    = [p_i.q[3] for p_i in current_particle_state],
    ), n, t)
end

function polar_shape_minimal_xy!(file, current_particle_state, current_field_state, n, Tsave, t,framecounter)

    write_frame!(file, "frames/particles/$framecounter", (
        id   = [p_i.id   for p_i in current_particle_state],
        type = [p_i.type for p_i in current_particle_state],
        R    = [p_i.R    for p_i in current_particle_state],

        x    = [p_i.x[1] for p_i in current_particle_state],
        y    = [p_i.x[2] for p_i in current_particle_state],


        xuw    = [p_i.xuw[1] for p_i in current_particle_state],
        yuw    = [p_i.xuw[2] for p_i in current_particle_state],

        vx    = [p_i.v[1] for p_i in current_particle_state],
        vy    = [p_i.v[2] for p_i in current_particle_state],

        px    = [p_i.p[1] for p_i in current_particle_state],
        py    = [p_i.p[2] for p_i in current_particle_state],
    ), n, t)

    write_frame!(file, "frames/sense_particles/$framecounter", (
        xsrel= [p_i.xsrel[j] for p_i in current_particle_state for j in eachindex(p_i.xsrel)],
        ysrel= [p_i.ysrel[j] for p_i in current_particle_state for j in eachindex(p_i.ysrel)],

        xs = [p_i.x[1] + p_i.xsrel[j] for p_i in current_particle_state for j in eachindex(p_i.xsrel)],
        ys = [p_i.x[2] + p_i.ysrel[j] for p_i in current_particle_state for j in eachindex(p_i.ysrel)],

        ids = [p_i.id for p_i in current_particle_state for j in eachindex(p_i.ysrel)],
        Rs = [p_i.Rs[j] for p_i in current_particle_state for j in eachindex(p_i.Rs)],
    )
    , n, t)

end

# function polar_shape_minimal_xy!(file, current_particle_state, current_field_state, n, Tsave, t,framecounter)

#     current_frame_group["n"] = n

#     current_frame_group["t"] = t

#     current_frame_group["id"] = [p_i.id for p_i in current_particle_state]

#     current_frame_group["type"] = [p_i.type for p_i in current_particle_state]

#     current_frame_group["R"] = [p_i.R for p_i in current_particle_state]

#     current_frame_group["x"] = [p_i.x[1] for p_i in current_particle_state]
#     current_frame_group["y"] = [p_i.x[2] for p_i in current_particle_state]


#     current_frame_group["vx"] = [p_i.v[1] for p_i in current_particle_state]
#     current_frame_group["vy"] = [p_i.v[2] for p_i in current_particle_state]

#     current_frame_group["px"] = [p_i.p[1] for p_i in current_particle_state]
#     current_frame_group["py"] = [p_i.p[2] for p_i in current_particle_state]

#     current_frame_group["xsrel"] = [p_i.xsrel[j] for p_i in current_particle_state for j in eachindex(p_i.xsrel)]
#     current_frame_group["ysrel"] = [p_i.ysrel[j] for p_i in current_particle_state for j in eachindex(p_i.ysrel)]


#     #current_frame_group["xs"] = [p_i.x[1] + p_i.xsrel[j] for p_i in current_particle_state for j in eachindex(p_i.xsrel)]
#     #current_frame_group["ys"] = [p_i.x[2] + p_i.ysrel[j] for p_i in current_particle_state for j in eachindex(p_i.ysrel)]

#     current_frame_group["ids"] = [p_i.id for p_i in current_particle_state for j in eachindex(p_i.ysrel)]
#     current_frame_group["Rs"] = [p_i.Rs[j] for p_i in current_particle_state for j in eachindex(p_i.Rs)]


#     return current_frame_group


# end


# function single_field_xy_10!(current_frame_group, current_particle_state, current_field_state, n, Tsave, t,framecounter)


#     if (n-1)%(10*Tsave)==0
#         current_frame_group["field_n"] = n

#         current_frame_group["field_t"] = t


#         current_frame_group["field_id"] = [field.id for field in current_field_state]

#         current_frame_group["field_type"] = [field.type for field in current_field_state]
#         current_frame_group["field_bin_centers_x"] = current_field_state[1].bin_centers[1]
#         current_frame_group["field_bin_centers_y"] = current_field_state[1].bin_centers[2]

#         current_frame_group["field_C"] = current_field_state[1].C


#     end

#     return current_frame_group

# end


#module end
end