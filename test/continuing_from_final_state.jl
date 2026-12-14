using JAMS
using JLD2
using GLMakie



rxfile = jldopen("/Users/kammeraat/Downloads/test_relax_again/sa_JAMS_final_state.jld2")

rx = rxfile["SIM"]

function sa_step(rx)
    forces = (Forces.repulsive_soft_disk([1,2],[1 2 ;2 2]),)

    dofevolvers = ()


    
    initial_state = deepcopy(rx.final_particle_state)
    display(length(initial_state))


    system = System(sizes=rx.system.sizes, initial_particle_state = initial_state,forces = forces, dofevolvers = dofevolvers, Periodic=false,rcut_pair_global=rx.system.rcut_pair_global);

    sim = 🔥(system,0.01, 1e5,Tplot=10,fps=60,plot_functions=(LPlot.disks_v2!,LPlot.directors!),plotdim=2, early_end_event = EarlyEnd.mechanical_equilibrium(1,1e-16))#, Tsave =20, save_folder_path = joinpath(homedir(),"testdata_JARS"), save_tag = "sa", save_functions=(Save.polar_particle!,)); 
    return sim;

end

sa_step(rx)

