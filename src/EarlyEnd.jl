module EarlyEnd

#Template: 
# function check_early_ending(current_particle_state, current_field_state, neighbours, t, dt, system, early_end)

    
#     condition_met = check ? true : false

#     return condition_met
# end



struct mechanical_equilibrium
    ontypes::Union{Int64,Vector{Int64}}
    total_force_squared_threshold::Float64
end

function check_early_ending(current_particle_state, current_field_state, neighbours, t, dt, system, early_end_event::mechanical_equilibrium)

    all_below =true
    for i in eachindex(current_particle_state)

        p_i = current_particle_state[i]
        
        if p_i.type in early_end_event.ontypes
            all_below = (sum(abs2, p_i.f) < early_end_event.total_force_squared_threshold) && all_below
        end
    end

    return condition_met = all_below

end


#module end
end