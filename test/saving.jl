
using JAMS
using GLMakie
using HDF5

const POLAR_COLUMNS = ["R", "x", "y", "z", "xuw", "yuw", "zuw", "vx", "vy", "vz", "px", "py", "pz", "qx", "qy", "qz"]

function polar_particle_packed!(current_frame_group, current_particle_state, current_field_state, n, Tsave, t, framecounter)
    attrs(current_frame_group)["n"] = n
    attrs(current_frame_group)["t"] = t

    current_frame_group["id"]   = [p_i.id for p_i in current_particle_state]
    current_frame_group["type"] = [p_i.type for p_i in current_particle_state]

    # One row per particle, one column per entry of POLAR_COLUMNS
    current_frame_group["data"] = stack(((p_i.R, p_i.x..., p_i.xuw..., p_i.v..., p_i.p..., p_i.q...) for p_i in current_particle_state); dims=1)
    if framecounter == 1
        attrs(current_frame_group["data"])["columns"] = POLAR_COLUMNS
    end

    return current_frame_group
end

function simulation()

    forces = (Forces.self_align_with_v(1,0.,false),Forces.self_propulsion(1,0.2),Forces.planar_rotational_noise(ontypes=1,Dr=.01),Forces.repulsive_soft_disk(1,1.),)

    dofevolvers = (DOFevolvers.overdamped_xvf(1),DOFevolvers.overdamped_pqT_xyc(1))

    N=1

    L =  100.

    initial_state = ParticleState([ Particles.Polar(id=i,type=1,R=1, x=[rand(Uniform(-L/2, L/2)) , rand(Uniform(-L/2,L/2)),0],p=normalize([rand(Normal(0, 1)),rand(Normal(0, 1)),0])) for i=1:N ])


    display(L)
    sizes = (L,L,2.);
    print(sizes)


    system = System(sizes=sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=true,rcut_pair_global=2.5);
    
    sim = Euler_integrator(system, 0.01, 10000,Tplot=10,fps=60,plot_functions=(LPlot.disks_v_orientation!,LPlot.directors!),plotdim=2, 
    Tsave=250, save_tag ="10000_v3" , save_functions= (Save.polar_particle!,), save_folder_path = joinpath(homedir(),"test_saving_JAMS"),
    ); 
    return sim;

end


sim = simulation()



