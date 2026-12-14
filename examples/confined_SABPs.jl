using JAMS

using GLMakie

function relaxation()
    forces = (Forces.repulsive_soft_disk([1,2],[1 2 ; 2 2]),)

    dofevolvers = (DOFevolvers.overdamped_xvf(1),DOFevolvers.overdamped_pqT_xyc(1))

    aspect = 1
    Lx = 170. *aspect
    Ly = Lx /aspect^2
    phi = 0.5
    poly=15e-2
    l = 2.0
    xs, ys = Initial.box(l, Lx, Ly)
    Nb = length(xs)
    Rb =rand(Uniform(1-poly, 1+poly),Nb)

    A = Lx*Ly - pi *sum(Rb.^2)/2
    Nint = trunc(Int64,cld(A*phi,pi))
    Rint = rand(Uniform(1-poly, 1+poly),Nint)
    display(Nint+Nb)

    pd = [ Particles.Polar(id=i,type=1,R=Rint[i], x=[rand(Uniform(-Lx/2 +0.5, Lx/2 - 0.5)) , rand(Uniform(-Ly/2 +0.5, Ly/2 - 0.5)),0],p=normalize([rand(Normal(0, 1)),rand(Normal(0, 1)),0])) for i=1:Nint ]

    initial_state = ParticleState( append!(pd,[ Particles.Polar(id=i+Nint,type=2,R=Rb[i], x=[xs[i] , ys[i],0],p=normalize([rand(Normal(0, 1)),rand(Normal(0, 1)),0])) for i=1:Nb ]))
    

    sizes = (Lx+4, Ly+4,1.);
    print(sizes)

    system = System(sizes=sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=true,rcut_pair_global=2.5*(1+poly));

    sim = FIRE(system,0.1, 1e5,Tplot=100,fps=60,plot_functions=(LPlot.disks_v2!,),plotdim=2, early_end_event=EarlyEnd.mechanical_equilibrium(1,1e-16))#, Tsave =20, save_folder_path = joinpath(homedir(),"testdata_JARS"), save_tag = "rx", save_functions=(Save.polar_particle!,)); 
    return sim;

end
rx=relaxation()


function sa_step(rx)
    a = 2.5
    D = 0.8

    forces = (Forces.morse([1,2],D*ones(2,2),a*ones(2,2)),Forces.self_align_with_v(1,0.5,true),Forces.self_propulsion(1,0.02),Forces.planar_rotational_noise(ontypes=1,Dr=0.05),Forces.repulsive_soft_disk([1,2],[1 2 ; 2 2]),)

    dofevolvers = (DOFevolvers.overdamped_xvf(1),DOFevolvers.overdamped_pqT_xyc(1))


    
    initial_state = deepcopy(rx.final_particle_state)
    display(length(initial_state))


    system = System(sizes=rx.system.sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=false,rcut_pair_global=4.);

    sim = Euler_integrator(system,0.01, 1e5,Tplot=10,fps=60,plot_functions=(LPlot.disks_v_orientation!,LPlot.directors!),plotdim=2)#, Tsave =20, save_folder_path = joinpath(homedir(),"testdata_JARS"), save_tag = "sa", save_functions=(Save.polar_particle!,)); 
    return sim;

end

sa=sa_step(rx)



