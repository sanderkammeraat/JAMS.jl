
using JAMS
using GLMakie

function my_polar_particle!(file, current_particle_state, current_field_state, n, Tsave, t, framecounter)
    Save.write_frame!(file, "frames/particles/$framecounter", (
        id   = [p_i.id   for p_i in current_particle_state],
        #type = [p_i.type for p_i in current_particle_state],
        #R    = [p_i.R    for p_i in current_particle_state],

        #x    = [p_i.x[1] for p_i in current_particle_state],
        #y    = [p_i.x[2] for p_i in current_particle_state],
        #z    = [p_i.x[3] for p_i in current_particle_state],

        xuw    = [p_i.xuw[1] for p_i in current_particle_state],
        yuw    = [p_i.xuw[2] for p_i in current_particle_state],
        zuw    = [p_i.xuw[3] for p_i in current_particle_state],

        vx    = [p_i.v[1] for p_i in current_particle_state],
        vy    = [p_i.v[2] for p_i in current_particle_state],
        vz    = [p_i.v[3] for p_i in current_particle_state],

        px    = [p_i.p[1] for p_i in current_particle_state],
        py    = [p_i.p[2] for p_i in current_particle_state],
        pz    = [p_i.p[3] for p_i in current_particle_state],

        #qx    = [p_i.q[1] for p_i in current_particle_state],
        #qy    = [p_i.q[2] for p_i in current_particle_state],
        #qz    = [p_i.q[3] for p_i in current_particle_state],
    ), n, t)
end

function simulation()

    forces = (Forces.self_align_with_v(1,0.,false),Forces.self_propulsion(1,0.2),Forces.planar_rotational_noise(ontypes=1,Dr=.01),Forces.repulsive_soft_disk(1,1.),)

    dofevolvers = (DOFevolvers.overdamped_xvf(1),DOFevolvers.overdamped_pqT_xyc(1))

    N=1000

    L =  100.

    initial_state = ParticleState([ Particles.Polar(id=i,type=1,R=1, x=[rand(Uniform(-L/2, L/2)) , rand(Uniform(-L/2,L/2)),0],p=normalize([rand(Normal(0, 1)),rand(Normal(0, 1)),0])) for i=1:N ])


    display(L)
    sizes = (L,L,2.);
    print(sizes)


    system = System(sizes=sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=true,rcut_pair_global=2.5);
    
    sim = Euler_integrator(system, 0.01, 25000,Tplot=nothing,fps=60,plot_functions=(LPlot.disks_v_orientation!,LPlot.directors!),plotdim=2, 
    Tsave=250, save_tag ="250_25000_v13" , save_functions= (my_polar_particle!,), save_folder_path = joinpath(homedir(),"test_saving_JAMS"),
    ); 
    return sim;

end


sim = simulation()

using JLD2
using HDF5

file = h5open(joinpath(homedir(),"test_saving_JAMS","250_25000_v12_raw_data.h5"),"r")

x1 = Save.read_frame(file,"/frames/particles/1",:xuw)
