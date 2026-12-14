@inline function periodic!(p_i, systemsizes)

    p_i.x = mod.(p_i.x .+ systemsizes ./ 2, systemsizes) .- systemsizes ./ 2
    return p_i
end


#Initialize unwrapped coordinates to save the user the hassle to set equal to the initial wrapped coordinates
function init_unwrap!(p_i, t)

    if t==0
        p_i.xuw= copy(p_i.x)
    end

    return p_i
end
#Initialize forces and torques to zero, for easy chaining of sims
function init_f_T!(p_i, t)

    if t==0
        p_i.f*=0.
        p_i.T*=0.
    end
    return p_i
end


#Optimize for field indices
function minimal_image_closest_field_center(x, bin_centers, lbin)

    x_ind = length(bin_centers[1])>1 ? clamp(round(Int, (x[1] - bin_centers[1][2]) / lbin) + 2, 2, length(bin_centers[1])-1) : 1
    y_ind = length(bin_centers[2])>1 ? clamp(round(Int, (x[2] - bin_centers[2][2]) / lbin) + 2, 2, length(bin_centers[2])-1) : 1

    z_ind = length(bin_centers[3])>1 ? clamp(round(Int, (x[3] - bin_centers[3][2]) / lbin) + 2, 2, length(bin_centers[3])-1) : 1

    return  SVector{3, Int64}(x_ind, y_ind, z_ind)

end






export System
"""
    System(; sizes, initial_particle_state, forces, dofevolvers, Periodic, rcut_pair_global, skinfactor=0.3, kwargs...)

Everything that defines a simulation except the integration settings: the box, the initial
state, the forces and the DOF evolvers. Pass it to [`Euler_integrator`](@ref).

# Keywords

- `sizes`: box lengths `(Lx, Ly, Lz)`. The box spans `-L/2` to `L/2` in each direction.
    Always give three lengths; for a 2D simulation, put all particles at `z = 0` and use a
    small `Lz`.
- `initial_particle_state`: the particles at `t = 0`, as a [`ParticleState`](@ref)
- `forces`: tuple of forces, e.g. `(Forces.self_propulsion(1, 0.2), Forces.repulsive_soft_disk(1, 1.0))`.
    Use a tuple, not a vector: the engine specializes on the exact combination of forces.
- `dofevolvers`: tuple of DOF evolvers, e.g. `(DOFevolvers.overdamped_xvf(1),)`
- `Periodic`: `true` for periodic boundary conditions in all directions. With `false`,
    particles must stay inside the box; the simulation stops with an error if one leaves it.
- `rcut_pair_global`: cutoff distance for all pair forces. Pairs further apart are never
    evaluated. It also sets the size of the cells and the Verlet radius used to find
    neighbours, so choose it as small as your pair forces allow, e.g. twice the largest
    radius for soft disks.
- `skinfactor`: thickness of the Verlet skin, as a fraction of `rcut_pair_global`
    (**Default**: `0.3`). Neighbour lists contain all pairs within
    `rcut_pair_global * (1 + skinfactor)` and are rebuilt once a particle has moved more than
    half the skin. A larger value means fewer rebuilds but longer lists.
- `initial_field_state`: tuple of fields (**Default**: `()`)
- `field_updaters`: tuple of field updaters (**Default**: `()`)
"""
@kwdef struct System{Tips, Tifs, Tfor , Tfu , Tdof}

    #Vector that determines the linear size of the system
    sizes::NTuple{3, Float64}

    #Array containing particles in a specific state
    initial_particle_state::Tips

    #Array containing fields in a specific state
    initial_field_state::Tifs = ()

    #Array of force structs:
    forces::Tfor

    field_updaters::Tfu = ()
    
    #Array of structs to evolve dof (and reinitialize forces)
    dofevolvers::Tdof

    #Spatially periodic boundary conditions?
    Periodic::Bool

    #Global cutoff for pairwise interactions
    rcut_pair_global::Float64

    #Verlet list skin = skinfactor * rcut_pair_global
    skinfactor::Float64 = 0.3
end
#Output formatter to conveniently chain simulations in one .jl file without the need of intermediate saving to disk
"""
    SIM

Result of [`Euler_integrator`](@ref). Use it to inspect the final state, or to start a new
simulation from where the previous one ended (see *Chaining simulations* in the docs).

# Fields

- `final_particle_state`: particle state at the end of the simulation
- `final_field_state`: field state at the end of the simulation
- `dt`: timestep used
- `t_stop`: end time used
- `system`: the [`System`](@ref) that was simulated (it still contains the *initial* state)
- `finished`: `true` if the simulation ran to the end
"""
struct SIM{T1, T2, T3, T4}
    final_particle_state::T1
    final_field_state::T2
    dt::T3
    t_stop::T4
    system::System #Note that system will contain the initial states
    finished::Bool
end


function save_raw_obj_data!(file_group, obj)

    obj_name = string(nameof(typeof(obj)))

    field_names = fieldnames(typeof(obj))

    obj_group = create_group(file_group, obj_name)

    for field_name in field_names

        name = string(field_name)
        val = getfield(obj, field_name)

        if val isa Bool
            obj_group[name] = string(val)
        elseif val isa StaticArray
            obj_group[name] = collect(val)
        elseif name == "interpolation_function"
            #Do nothing
        else
            obj_group[name] = val
        end

    end

    return file_group
end


function save_raw_metadata!(file, system,external_forces,pair_forces, field_forces,local_dofevolvers, global_dofevolvers, field_dofevolvers, dt,t_stop,Tsave,save_tax, master_seed)

    create_group(file, "system")

    create_group(file["system"],"forces")

    create_group(file["system"]["forces"],"external")

    create_group(file["system"]["forces"],"pair")

    create_group(file["system"]["forces"],"field")


    for force in external_forces

        group = file["system"]["forces"]["external"]

        save_raw_obj_data!(group, force)

    end
    for force in pair_forces

        group = file["system"]["forces"]["pair"]

        save_raw_obj_data!(group, force)

    end
    for force in field_forces

        group = file["system"]["forces"]["field"]

        save_raw_obj_data!(group, force)

    end

    create_group(file["system"],"field_updaters")


    for fieldupdater in system.field_updaters

        group = file["system"]["field_updaters"]

        save_raw_obj_data!(group, fieldupdater)

    end

    create_group(file["system"],"dofevolvers")

    create_group(file["system"]["dofevolvers"],"local")

    create_group(file["system"]["dofevolvers"],"global")

    create_group(file["system"]["dofevolvers"],"field")


    for dofevolver in local_dofevolvers

        group = file["system"]["dofevolvers"]["local"]

        save_raw_obj_data!(group, dofevolver)
    end

    for dofevolver in global_dofevolvers

        group = file["system"]["dofevolvers"]["global"]

       save_raw_obj_data!(group, dofevolver)
    end

    for dofevolver in field_dofevolvers

        group = file["system"]["dofevolvers"]["field"]

        save_raw_obj_data!(group, dofevolver)
    end

    create_group(file, "integration_info")

    #Next line takes too much space
    #file["integration_info"]["integration_tax"] = integration_tax

    file["integration_info"]["Tsave"] = Tsave

    file["integration_info"]["save_tax"] = save_tax

    file["integration_info"]["dt"] = dt

    file["integration_info"]["t_stop"] = t_stop

    file["integration_info"]["master_seed"] = string(master_seed)


    file["system"]["sizes"] = collect(system.sizes)
    file["system"]["rcut_pair_global"] = system.rcut_pair_global
    file["system"]["skinfactor"] = system.skinfactor
    file["system"]["periodic"] = string(system.Periodic)

    return file

end


export Euler_integrator 
"""
    Euler_integrator(system, dt, t_stop; kwargs...) -> SIM
Evolves the initial state defined in system according to the forces and DOFevolvers in it, using the Euler(-Maruyama) algorithm.
Returns SIM struct with final states for chaining simulations.

# Arguments

- `system`: Instance of System struct
- `dt`: Integration time step size
- `t_stop`: Integration end time

# Keywords

- `seed`: master seed for reproducibility
    (**Default**: `nothing`)
- `Tsave`: Save every Tsave dt-steps
    (**Default**: `nothing`)
- `save_functions`: Tuple of functions to save data
    (**Default**: `nothing`)
- `save_folder_path`: Folder path to save data (need not exist)
    (**Default**: `nothing`)
- `save_tag`: Add custom name to save file name, so that it becomes "save_tag.raw_data.h5"
    (**Default**: `nothing`)
- `Tplot`: Plot every Tplot dt-steps
    (**Default**: `nothing`)
- `fps`: Default frames per second for rendering of live plotting
    (**Default**: `30`)
- `plot_functions`: Tuple of plot function to live plot
    (**Default**: `nothing`)
- `plotdim`: Default plotting dimension, change to 3 for 3d plot
    (**Default**: `2`)
- `record_folder_path`: Folder path to save live recording in, need not exist
    (**Default**: `nothing`)
- `crf`: Default compression rate for saving the live recording
    (**Default**: `23`)
- `res`: Pixel resoluation of plotting, e.g. (1000,1000)
    (**Default**: `nothing`)
- `format`: Default format for saving live recording
    (**Default**: `"mp4"`)
- `sbs`: Set to true for side-by-side plotting, to be used i.c.m. with plotdim=3
    (**Default**: `false`)

# Output files

With `Tsave`, `save_functions` and `save_folder_path` set, three files are written to
`save_folder_path` (prefixed with `save_tag_` if `save_tag` is given):

- `raw_data.h5`: HDF5 file with the parameters of the system, forces and DOF evolvers, and
    one group `frames/1`, `frames/2`, ... per saved frame, filled by the `save_functions`
- `JAMS_container.jld2`: the [`System`](@ref) and integration settings (Julia objects)
- `JAMS_final_state.jld2`: the final state as a [`JAMS.SIM`](@ref) under the key `"SIM"`

The simulation refuses to start if these files already exist, so nothing is overwritten.

Live plotting (`Tplot`, `plot_functions`) requires `using GLMakie` after `using JAMS`.
"""
function Euler_integrator(system, dt, t_stop; seed=nothing, Tsave=nothing, save_functions=nothing, save_folder_path=nothing, save_tag=nothing, Tplot=nothing, fps=30, plot_functions=nothing,plotdim=2,record_folder_path=nothing,crf=23,res=nothing,format="mp4",sbs=false, early_end_event=nothing)


    integration_tax = collect(0:dt:t_stop)



    #This is really amazing: Julia rng is dependent on the task spawn structure, NOT on the 
    # parallel executation schedule, see https://julialang.org/blog/2021/11/julia-1.7-highlights/#new_rng_reproducible_rng_in_tasks
    # for more info, so this makes the program, even with multithreading and dynamic thread scheduling reproducible if we create a rng for every particle and field!
    # See for info https://github.com/JuliaLang/julia/issues/49064 !!
    if !isnothing(seed)
        master_seed = seed
        Random.seed!(seed)

    else
    #Otherwise generate one for reproducibility
    #Reset seed in case user used a specific seed for initial conditions
        Random.seed!()
        seed = rand(1:100000000000000000000000000000)
        master_seed = seed
        Random.seed!(seed)
    end
    



    if system.Periodic==false
        @warn ("JAMS: System is set to non-periodic: you should make sure particles always stay in system sizes for correctly working cell lists. The program will catch this by throwing an error if a particle is detected outside the box.")
    else
        #Minimal image requires rcutoff <L/2
        for dim=1:2
            if system.sizes[dim]/2 <  system.rcut_pair_global
                error("JAMS: minimal image convention requires cutoff to be smaller than L/2. Increase box sizes.")
            end
        end
        if system.sizes[3]/2 <  system.rcut_pair_global
            all_z_0 = true
            for p_i in system.initial_particle_state
                all_z_0 = all_z_0 * (p_i.x[3]==0.)
            end
            if all_z_0==false
                error("JAMS: minimal image convention requires cutoff to be larger than L/2. Increase box sizes.")
            end
        end
    end
    let T = eltype(system.initial_particle_state)
        if !isconcretetype(T) && !(T isa Union)
            error("JAMS: initial particle state must be wrapped in ParticleState(...), so it gets concretely typed. Or type it yourself.")
        end
    end

    current_particle_state = deepcopy(system.initial_particle_state)
    current_field_state = deepcopy(system.initial_field_state)

    cells = construct_cell_list(system)

    neighbours = construct_neighbour_list(cells, current_particle_state, system)

    external_forces = Tuple(force for force in system.forces if isa(force, Forces.ExternalForce))
    pair_forces = Tuple(force for force in system.forces if isa(force, Forces.PairForce))

    field_forces = Tuple(force for force in system.forces if isa(force, Forces.FieldForce))


    Next = length(external_forces)
    Npair = length(pair_forces)

    Nfield = length(field_forces)

    Nfieldu = length(system.field_updaters)

    local_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.LocalDOFevolver))

    global_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.GlobalDOFevolver))

    field_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.FieldDOFevolver))

    





    rngs_fields = [Xoshiro(master_seed+i) for i in eachindex(current_field_state)]

    #Assuming number of fields stay constant
    rngs_particles = [Xoshiro(length(current_field_state)+master_seed+i) for i in eachindex(current_particle_state)]


    if !isnothing(Tsave)
        save_nax = [n for n in eachindex(integration_tax) if (n-1)%Tsave==0]
        save_tax = [ integration_tax[n] for n in eachindex(integration_tax) if (n-1)%Tsave==0 ]

        #Prepare save folder
        #If folder already exists, simply returns folder path. If folder is not existing, it will create the (sub)folders and return the path
        mkpath(save_folder_path)

        if isnothing(save_tag)
            JAMS_file_name = "JAMS_container.jld2"

            JAMS_final_state_file_name = "JAMS_final_state.jld2"
            
            raw_data_file_name = "raw_data.h5"
        else
            JAMS_file_name = save_tag * "_"* "JAMS_container.jld2"

            JAMS_final_state_file_name = save_tag * "_"* "JAMS_final_state.jld2"
            
            raw_data_file_name = save_tag * "_"*"raw_data.h5"
        end

        if isfile(joinpath(save_folder_path, JAMS_file_name)) || isfile(joinpath(save_folder_path, raw_data_file_name)) ||  isfile(joinpath(save_folder_path, JAMS_final_state_file_name))
            error("JAMS: Specified save folder already contains JAMS file(s): " * JAMS_file_name * " and/or " * raw_data_file_name*". JAMS aborted to prevent overwriting.")
        end

        #Store system and integration info in JAMS container
        jldopen(joinpath(save_folder_path, JAMS_file_name),"a+") do JAMS_file

            JAMS_file["system"] = system

            #It takes too much space to save the full integration axis
            #JAMS_file["integration_info/integration_tax"] = integration_tax

            JAMS_file["integration_info/dt"] = dt

            JAMS_file["integration_info/t_stop"] = t_stop

            JAMS_file["integration_info/Tsave"] = Tsave

            JAMS_file["integration_info/save_tax"] = save_tax

            JAMS_file["integration_info/master_seed"] = master_seed

            if !isnothing(save_functions)
                JAMS_file["integration_info/save_functions"] = save_functions
            end

            if !isnothing(Tplot)

                JAMS_file["integration_info/Tplot"] = Tplot

                JAMS_file["integration_info/fps"] = fps

                JAMS_file["integration_info/plot_functions"] = plot_functions

                JAMS_file["integration_info/plotdim"] = plotdim


            end
            


        end

        #Store similar info in raw_data container
        h5open(joinpath(save_folder_path, raw_data_file_name),"cw") do raw_data_file

            save_raw_metadata!(raw_data_file, system,external_forces,pair_forces, field_forces,local_dofevolvers, global_dofevolvers, field_dofevolvers,dt, t_stop, Tsave,save_tax,master_seed)

        end
   
    end
    if !isnothing(Tsave)
        n_final_save = save_nax[end]
    else
        n_final_save = length(integration_tax)
    end

    if !isnothing(Tplot) 
        cpsO = Observable(current_particle_state)
        cfsO = Observable(current_field_state)
        tO = Observable(0.)
        f, ax = setup_system_plotting(system.sizes,plot_functions, plotdim,cpsO,cfsO,tO,fps,res=res, sbs=sbs)
        

    end
    video_stream = ( !isnothing(record_folder_path) && !isnothing(Tplot) ) ? VideoStream(f, format = format, framerate = fps, visible=true,compression=crf) : nothing
    #Open the files to update over simulation run time
    raw_data_file = !isnothing(Tsave) ? h5open(joinpath(save_folder_path, raw_data_file_name),"r+") : nothing


    #Loop over time
    #Variable to keep track of the number of frames saved
    frame_counter = 1

    end_condition_met = false
    
    try # Catch mechanism to close raw data file in case of an interruption
        @showprogress dt = 1 desc="JAMming in progress..." showspeed=true for (n, t) in pairs(integration_tax)
            
            current_particle_state = threaded_particle_step!(current_particle_state,Next,external_forces, Npair,pair_forces,t, dt, system,neighbours,rngs_particles)

            if Nfield>0
                for i in eachindex(current_particle_state)
                    p_i = PRow(current_particle_state, i)
                    contribute_field_forces!(p_i, current_field_state,field_forces, t, dt,system,rngs_particles)
                end
            end

            #Field update loop
            for i in eachindex(current_field_state)

                field_i = current_field_state[i]

                field_i = field_step!(i, field_i,current_field_state,Nfieldu,t,dt, system, rngs_fields)

                current_field_state[i] = field_i
            end

            #Check for early termination
            if !isnothing(early_end_event)
                end_condition_met = EarlyEnd.check_early_ending(current_particle_state, current_field_state, neighbours, t, dt, system, early_end_event)
            end

            if !isnothing(Tsave) && !isnothing(save_functions)
                if (n-1)%Tsave==0 || end_condition_met

    
                    for save_function in save_functions

                        save_function(raw_data_file,current_particle_state,current_field_state, n, Tsave, t,frame_counter)
                        
                    end

                    frame_counter+=1
                end
            end
            
            #Save the states before the final dof step
            if n==n_final_save || end_condition_met
                final_particle_state = deepcopy(current_particle_state)
                final_field_state = deepcopy(current_field_state)



                if !isnothing(Tsave)
                    jldopen(joinpath(save_folder_path, JAMS_final_state_file_name),"a+",iotype=IOStream ) do JAMS_file

                        JAMS_file["SIM"]=SIM(final_particle_state, final_field_state, deepcopy(dt), deepcopy(t_stop), deepcopy(system),true);
                    end
                end

                
            end


            #Only now evolve dofs of every particle
            #Local
            current_particle_state = threaded_dofevolver_step!(current_particle_state,local_dofevolvers,t, dt, system)


            #Or global. The order will first be

            for dofevolver in global_dofevolvers
                current_particle_state,current_field_state = DOFevolvers.evolve_globally!(current_particle_state, current_field_state, system, neighbours, dt, dofevolver)
            end

            #Perform checks

            current_particle_state = threaded_periodic_bc!(current_particle_state,system)

            if check_for_rebuild(neighbours, current_particle_state, system)
                cells = update_cells!(cells, current_particle_state)
                neighbours=update_neighbour_list!(neighbours, cells, current_particle_state, system)
            end

            #DOF evolver fields
            for i in eachindex(current_field_state)

                field_i = current_field_state[i]

                for dofevolver in field_dofevolvers
                    field_i=DOFevolvers.evolve_field!(field_i, t, dt, dofevolver)
                end
            end



            
            if !isnothing(Tplot)
                if (n-1)%Tplot==0 || end_condition_met
                    if !isopen(f.scene)
                        GLMakie_window_closeall()
                        error("Closing the program, because live plotting window is closed.")
                    end
                    notify(cpsO)#[] = current_particle_state
                    notify(cfsO)#[]= current_field_state
                    tO[] = t
                    if !isnothing(video_stream)
                        recordframe!(video_stream)
                    end
                end

            end

            end_condition_met && @info "JAMS: Early end event condition met at time t = $(t). Finishing simulation early."

            end_condition_met && break


        end

        return SIM(deepcopy(current_particle_state), deepcopy(current_field_state), deepcopy(dt), deepcopy(t_stop), deepcopy(system),true);

    catch e

        println("Safely aborting")
        rethrow(e)

    finally 
        if !isnothing(Tsave)
            flush(raw_data_file)
            close(raw_data_file)
        end
        if !isnothing(video_stream)
            save( joinpath(mkpath(record_folder_path),"movie."*format), video_stream)
        end
    end
end

function threaded_particle_step!(current_particle_state,Next,external_forces, Npair,pair_forces,t, dt, system,neighbours,rngs_particles)
    Threads.@threads for i in eachindex(current_particle_state)

            p_i = PRow(current_particle_state, i)
            init_unwrap!(p_i, t)
            init_f_T!(p_i, t)
            particle_step!(i,p_i,current_particle_state,Next,external_forces, Npair,pair_forces,t, dt, system,neighbours,rngs_particles)
        end
    return current_particle_state
end

function threaded_dofevolver_step!(current_particle_state,local_dofevolvers,t, dt, system)
    Threads.@threads for i in eachindex(current_particle_state)
        p_i = PRow(current_particle_state, i)
        local_dofevolver_iterate!(p_i, t, dt, local_dofevolvers)
    end
    return current_particle_state
end
function threaded_periodic_bc!(current_particle_state,system)
    Threads.@threads for i in eachindex(current_particle_state)
        p_i = PRow(current_particle_state, i)

        #apply periodic boundary conditions
        if system.Periodic
            periodic!(p_i, system.sizes)
        end
        check_outside_system(i, p_i, system.sizes)
    end
    return current_particle_state
end

#Using foreach is more idiomatic to Julia. 
#However, we want to guarentee that the tuple of forces are unrolled for every length of the tuple.
#Therefore we 'manually' unroll the tuple by using the @generated macro
# function local_dofevolver_iterate!(p_i, t, dt, local_dofevolvers)

#     foreach(dofevolver->evolve_locally!(p_i, t, dt, dofevolver), local_dofevolvers)

#     return p_i
# end
# Use @inline to reduce function call overheads
@generated function local_dofevolver_iterate!(p_i, t, dt, local_dofevolvers::NTuple{N, Any}) where N
    quote
        @nexprs $N k -> @inline DOFevolvers.evolve_locally!(p_i, t, dt, local_dofevolvers[k])
        return p_i
    end
end

# function external_force_iterate!(p_i, t, dt,rngs_particles, system, external_forces)

#     foreach(force->contribute_external_force!(p_i, t, dt,rngs_particles, system, force), external_forces)

#     return p_i
# end

@generated function external_force_iterate!(p_i, t, dt,rngs_particles, system, external_forces::NTuple{N, Any}) where N
    quote
        @nexprs $N k -> @inline Forces.contribute_external_force!(p_i, t, dt,rngs_particles, system, external_forces[k])
        return p_i
    end
    
end

# function pair_force_iterate!(p_i, p_j, dx, dxn, t, dt,rngs_particles, system, pair_forces)

#     foreach(force->contribute_pair_force!(p_i, p_j, dx, dxn, t, dt,rngs_particles, system, force),pair_forces)
    
#     return p_i
# end

@generated function pair_force_iterate!(p_i, p_j, dx, dxn, t, dt, rngs_particles, system, pair_forces::NTuple{N, Any}) where N
    quote
        @inline @nexprs $N k -> @inline Forces.contribute_pair_force!(p_i, p_j, dx, dxn, t, dt, rngs_particles, system, pair_forces[k])
        return p_i
    end
end

# function field_force_iterate!(p_i, field_j, field_indices, t, dt,rngs_particles, system, field_forces)
#     foreach(force->contribute_field_force!(p_i, field_j, field_indices, t, dt,rngs_particles, system, force),field_forces)
#     return p_i, field_j
# end

@generated function field_force_iterate!(p_i, field_j, field_indices, t, dt,rngs_particles, system, field_forces::NTuple{N, Any}) where N
    quote
        @nexprs $N k -> @inline Forces.contribute_field_force!(p_i, field_j, field_indices, t, dt,rngs_particles, system, field_forces[k])
        return p_i
    end
end



function particle_step!(i, p_i,current_particle_state, Next,external_forces,Npair,pair_forces,t, dt, system,neighbours,rngs_particles)
    if Npair>0
        contribute_pair_forces!(i,p_i, current_particle_state ,pair_forces,t, dt, system,neighbours,rngs_particles)
    end
    if Next>0
        external_force_iterate!(p_i, t, dt,rngs_particles, system, external_forces)
    end
    return p_i
end

function check_outside_system(i,p_i, system_sizes)
    for j in eachindex(p_i.x)
        if p_i.x[j]>system_sizes[j]/2 || p_i.x[j]<-system_sizes[j]/2
            error("JAMS: Particle i = $i is outside simulation box dimension $j. This invalidates cell lists. Suggested fix: make sure particles always stay inside system sizes by increasing the system size of the relevant dimension.")
        end
    end

end

#currently not using current_field_state as there are currently no pair interactions betwen fields, but allow for the implementation.
function field_step!(i, field_i,current_field_state,Nfieldu,t,dt, system, rngs_fields)
    if Nfieldu>0
        for field_updater in system.field_updaters
            field_i=FieldUpdaters.contribute_field_update!(field_i, t, dt, field_updater, rngs_fields)
        end
    end

    return field_i

end


function contribute_field_forces!(p_i, current_field_state,field_forces, t, dt,system, rngs_particles)

    
    for (j, field_j) in pairs(current_field_state)
        field_indices = minimal_image_closest_field_center(p_i.x, field_j.bin_centers, field_j.lbin)

        field_force_iterate!(p_i, field_j, field_indices, t, dt,rngs_particles, system, field_forces)
        

    end
    return p_i, current_field_state
end




function contribute_pair_forces!(i,p_i, current_particle_state, pair_forces, t, dt,system,neighbours,rngs_particles)


    @inbounds for n in neighbours.group_edges[i]:(neighbours.group_edges[i+1]-1)

        j = neighbours.grouped_neighbour_ids[n]

        p_j =  current_particle_state[j]

        dx = minimal_image_difference(p_i.x, p_j.x, system.sizes, system.Periodic)

        dxn2 = sum(abs2,dx)
        
        if dxn2<=system.rcut_pair_global^2
            dxn = sqrt(dxn2)

            pair_force_iterate!(p_i, p_j, dx, dxn, t, dt,rngs_particles, system, pair_forces)

        end
    end
    return p_i
end


######################### 
# Based on Bitzek e.a. Phys. Rev. Lett. 97, 170201, https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.97.170201
export FIRE
function FIRE(system, dt, t_stop; early_end_event,  Nmin =5, f_inc=1.1, f_dec=0.5, alpha_start=0.1, f_alpha=0.99, dt_max = 1000*dt, seed=nothing, Tsave=nothing, save_functions=nothing, save_folder_path=nothing, save_tag=nothing, Tplot=nothing, fps=30, plot_functions=nothing,plotdim=2,record_folder_path=nothing,crf=23,res=nothing,format="mp4",sbs=false)


    integration_tax = collect(0:dt:t_stop)

    #FIRE Np
    NP=0
    alpha = alpha_start



    #This is really amazing: Julia rng is dependent on the task spawn structure, NOT on the 
    # parallel executation schedule, see https://julialang.org/blog/2021/11/julia-1.7-highlights/#new_rng_reproducible_rng_in_tasks
    # for more info, so this makes the program, even with multithreading and dynamic thread scheduling reproducible if we create a rng for every particle and field!
    # See for info https://github.com/JuliaLang/julia/issues/49064 !!
    if !isnothing(seed)
        master_seed = seed
        Random.seed!(seed)

    else
    #Otherwise generate one for reproducibility
    #Reset seed in case user used a specific seed for initial conditions
        Random.seed!()
        seed = rand(1:100000000000000000000000000000)
        master_seed = seed
        Random.seed!(seed)
    end
    



    if system.Periodic==false
        @warn ("JAMS: System is set to non-periodic: you should make sure particles always stay in system sizes for correctly working cell lists. The program will catch this by throwing an error if a particle is detected outside the box.")
    else
        #Minimal image requires rcutoff <L/2
        for dim=1:2
            if system.sizes[dim]/2 <  system.rcut_pair_global
                error("JAMS: minimal image convention requires cutoff to be smaller than L/2. Increase box sizes.")
            end
        end
        if system.sizes[3]/2 <  system.rcut_pair_global
            all_z_0 = true
            for p_i in system.initial_particle_state
                all_z_0 = all_z_0 * (p_i.x[3]==0.)
            end
            if all_z_0==false
                error("JAMS: minimal image convention requires cutoff to be larger than L/2. Increase box sizes.")
            end
        end
    end
    let T = eltype(system.initial_particle_state)
        if !isconcretetype(T) && !(T isa Union)
            error("JAMS: initial particle state must be wrapped in ParticleState(...), so it gets concretely typed. Or type it yourself.")
        end
    end

    current_particle_state = deepcopy(system.initial_particle_state)
    current_field_state = deepcopy(system.initial_field_state)

    cells = construct_cell_list(system)

    neighbours = construct_neighbour_list(cells, current_particle_state, system)

    external_forces = Tuple(force for force in system.forces if isa(force, Forces.ExternalForce))
    pair_forces = Tuple(force for force in system.forces if isa(force, Forces.PairForce))

    field_forces = Tuple(force for force in system.forces if isa(force, Forces.FieldForce))


    Next = length(external_forces)
    Npair = length(pair_forces)

    Nfield = length(field_forces)

    Nfieldu = length(system.field_updaters)

    local_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.LocalDOFevolver))

    global_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.GlobalDOFevolver))

    field_dofevolvers = Tuple(evolver for evolver in system.dofevolvers if isa(evolver, DOFevolvers.FieldDOFevolver))

    





    rngs_fields = [Xoshiro(master_seed+i) for i in eachindex(current_field_state)]

    #Assuming number of fields stay constant
    rngs_particles = [Xoshiro(length(current_field_state)+master_seed+i) for i in eachindex(current_particle_state)]


    if !isnothing(Tsave)
        save_nax = [n for n in eachindex(integration_tax) if (n-1)%Tsave==0]
        save_tax = [ integration_tax[n] for n in eachindex(integration_tax) if (n-1)%Tsave==0 ]

        #Prepare save folder
        #If folder already exists, simply returns folder path. If folder is not existing, it will create the (sub)folders and return the path
        mkpath(save_folder_path)

        if isnothing(save_tag)
            JAMS_file_name = "JAMS_container.jld2"

            JAMS_final_state_file_name = "JAMS_final_state.jld2"
            
            raw_data_file_name = "raw_data.h5"
        else
            JAMS_file_name = save_tag * "_"* "JAMS_container.jld2"

            JAMS_final_state_file_name = save_tag * "_"* "JAMS_final_state.jld2"
            
            raw_data_file_name = save_tag * "_"*"raw_data.h5"
        end

        if isfile(joinpath(save_folder_path, JAMS_file_name)) || isfile(joinpath(save_folder_path, raw_data_file_name)) ||  isfile(joinpath(save_folder_path, JAMS_final_state_file_name))
            error("JAMS: Specified save folder already contains JAMS file(s): " * JAMS_file_name * " and/or " * raw_data_file_name*". JAMS aborted to prevent overwriting.")
        end

        #Store system and integration info in JAMS container
        jldopen(joinpath(save_folder_path, JAMS_file_name),"a+") do JAMS_file

            JAMS_file["system"] = system

            #It takes too much space to save the full integration axis
            #JAMS_file["integration_info/integration_tax"] = integration_tax

            JAMS_file["integration_info/dt"] = dt

            JAMS_file["integration_info/t_stop"] = t_stop

            JAMS_file["integration_info/Tsave"] = Tsave

            JAMS_file["integration_info/save_tax"] = save_tax

            JAMS_file["integration_info/master_seed"] = master_seed

            if !isnothing(save_functions)
                JAMS_file["integration_info/save_functions"] = save_functions
            end

            if !isnothing(Tplot)

                JAMS_file["integration_info/Tplot"] = Tplot

                JAMS_file["integration_info/fps"] = fps

                JAMS_file["integration_info/plot_functions"] = plot_functions

                JAMS_file["integration_info/plotdim"] = plotdim


            end
            


        end

        #Store similar info in raw_data container
        h5open(joinpath(save_folder_path, raw_data_file_name),"cw") do raw_data_file

            save_raw_metadata!(raw_data_file, system,external_forces,pair_forces, field_forces,local_dofevolvers, global_dofevolvers, field_dofevolvers,dt, t_stop, Tsave,save_tax,master_seed)

        end
   
    end
    if !isnothing(Tsave)
        n_final_save = save_nax[end]
    else
        n_final_save = length(integration_tax)
    end

    if !isnothing(Tplot) 
        cpsO = Observable(current_particle_state)
        cfsO = Observable(current_field_state)
        tO = Observable(0.)
        f, ax = setup_system_plotting(system.sizes,plot_functions, plotdim,cpsO,cfsO,tO,fps,res=res, sbs=sbs)
        

    end
    video_stream = ( !isnothing(record_folder_path) && !isnothing(Tplot) ) ? VideoStream(f, format = format, framerate = fps, visible=true,compression=crf) : nothing
    #Open the files to update over simulation run time
    raw_data_file = !isnothing(Tsave) ? h5open(joinpath(save_folder_path, raw_data_file_name),"r+") : nothing


    #Loop over time
    #Variable to keep track of the number of frames saved
    frame_counter = 1

    end_condition_met = false

    dtd = dt
    td = 0.0
    
    try # Catch mechanism to close raw data file in case of an interruption
        @showprogress dt = 1 desc="JAMming in progress..." showspeed=true for (n, t) in pairs(integration_tax)

            

            current_particle_state = threaded_particle_step!(current_particle_state,Next,external_forces, Npair,pair_forces,td, dtd, system,neighbours,rngs_particles)

            

            if Nfield>0
                for i in eachindex(current_particle_state)
                    p_i = PRow(current_particle_state, i)
                    contribute_field_forces!(p_i, current_field_state,field_forces, td, dtd,system,rngs_particles)
                end
            end

            #Field update loop
            for i in eachindex(current_field_state)

                field_i = current_field_state[i]

                field_i = field_step!(i, field_i,current_field_state,Nfieldu,td,dtd, system, rngs_fields)

                current_field_state[i] = field_i
            end

            #Check for early termination
            if !isnothing(early_end_event)
                end_condition_met = EarlyEnd.check_early_ending(current_particle_state, current_field_state, neighbours, td, dtd, system, early_end_event)
            end

            if !isnothing(Tsave) && !isnothing(save_functions)
                if (n-1)%Tsave==0 || end_condition_met

    
                    for save_function in save_functions

                        save_function(raw_data_file,current_particle_state,current_field_state,frame_counter, Tsave, td,frame_counter)
                        
                    end

                    frame_counter+=1
                end
            end
            
            #Save the states before the final dof step
            if n==n_final_save || end_condition_met
                final_particle_state = deepcopy(current_particle_state)
                final_field_state = deepcopy(current_field_state)



                if !isnothing(Tsave)
                    jldopen(joinpath(save_folder_path, JAMS_final_state_file_name),"a+",iotype=IOStream ) do JAMS_file

                        JAMS_file["SIM"]=SIM(final_particle_state, final_field_state, deepcopy(dt), deepcopy(td), deepcopy(system),true);
                    end
                end

                
            end

            #FIRE


            P = 0.0
            v2 = 0.0
            f2 = 0.0
            dtref = dtd
            for i in eachindex(current_particle_state)
                p_i = PRow(current_particle_state, i)
                if p_i.type in early_end_event.ontypes

                    #Update according to MD step

                    P+= dot(p_i.v, p_i.f)

                    v2 += sum(abs2, p_i.v)

                    f2 += sum(abs2, p_i.f)

                    
                end
            end
            if f2>0.0
                fact = sqrt(v2/f2)
                for i in eachindex(current_particle_state)
                    p_i = PRow(current_particle_state, i)

                    if p_i.type in early_end_event.ontypes

                        p_i.v = (1-alpha) * p_i.v + alpha * fact* p_i.f
                    end
                end
            end

            
            
            if P>0
                NP+=1

                if NP>Nmin
                    dtd = min(dtd*f_inc, dt_max)

                    alpha = alpha * f_alpha
                end

            else #P<=0
                NP=0
                dtd = dtd*f_dec
                alpha = alpha_start
                for i in eachindex(current_particle_state)

                    p_i = PRow(current_particle_state, i)
                    if p_i.type in early_end_event.ontypes
                    
                        p_i.v *=0.0
                    end
                end


            end
            for i in eachindex(current_particle_state)
                p_i = PRow(current_particle_state, i)
                if p_i.type in early_end_event.ontypes
                    p_i.v+= p_i.f /p_i.m * dtref
                    p_i.x += p_i.v * dtref
                    p_i.xuw += p_i.v * dtref
                    #reinitialize
                    p_i.f *=0.0
                end
            end

            

            #Perform checks

            current_particle_state = threaded_periodic_bc!(current_particle_state,system)

            if check_for_rebuild(neighbours, current_particle_state, system)
                cells = update_cells!(cells, current_particle_state)
                neighbours=update_neighbour_list!(neighbours, cells, current_particle_state, system)
            end



            
            if !isnothing(Tplot)
                if (n-1)%Tplot==0 || end_condition_met
                    if !isopen(f.scene)
                        GLMakie_window_closeall()
                        error("Closing the program, because live plotting window is closed.")
                    end
                    notify(cpsO)#[] = current_particle_state
                    notify(cfsO)#[]= current_field_state
                    tO[] = td
                    if !isnothing(video_stream)
                        recordframe!(video_stream)
                    end
                end

            end

            end_condition_met && @info "JAMS: Early end event condition met at time t = $(td). Finishing simulation early."

            end_condition_met && break
            td+=dtd

        end

        return SIM(deepcopy(current_particle_state), deepcopy(current_field_state), deepcopy(dt), deepcopy(t_stop), deepcopy(system),true);

    catch e

        println("Safely aborting")
        rethrow(e)

    finally 
        if !isnothing(Tsave)
            flush(raw_data_file)
            close(raw_data_file)
        end
        if !isnothing(video_stream)
            save( joinpath(mkpath(record_folder_path),"movie."*format), video_stream)
        end
    end
end
#Just because we can, define an emoji alias for this relaxer
export 🔥
const 🔥 = FIRE
