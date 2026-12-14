
using JAMS

using GLMakie

function simulation()

    forces = (Forces.repulsive_soft_disk(1,1.),)

    dofevolvers = ()

    N=1000
    ϕ = 0.85
    poly=0.15
    Rs =rand(Uniform(1-poly, 1+poly),N)
    display(size(Rs))

    L =  sqrt(pi *sum(Rs.^2) / ϕ)

    initial_state = ParticleState([ Particles.Polar(id=i,type=1,R=Rs[i], x=[rand(Uniform(-L/2, L/2)) , rand(Uniform(-L/2,L/2)),0],p=normalize([rand(Normal(0, 1)),rand(Normal(0, 1)),0])) for i=1:N ])


    display(L)
    sizes = (L,L,2.);
    print(sizes)


    system = System(sizes=sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=true,rcut_pair_global=2.5*(1+poly));
    #Color corresponds to, in overdamped limit, |force_i|^2
    sim = 🔥(system,0.01, 1e5,Tplot=100,fps=60,plot_functions=(LPlot.disks_v2!,),plotdim=2, early_end_event=EarlyEnd.mechanical_equilibrium(1, 1e-16),
    #save_functions = (Save.polar_particle!,), Tsave=2000, save_folder_path = joinpath(homedir(),"test_saving_early_end_2")
    ); 

    return sim;

end


sim = simulation();



using JLD2

file = jldopen("/Users/kammeraat/test_saving_early_end_2/raw_data.h5")

length(file["frames"]["particles"])


close(file)


