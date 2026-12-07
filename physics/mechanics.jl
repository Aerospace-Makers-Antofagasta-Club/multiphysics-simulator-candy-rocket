module Mechanics

export force, acceleration, kinetic_energy, mechanical_work

function force(mass, acceleration)
    return mass * acceleration
end

function acceleration(force, mass)
    return force / mass
end

function kinetic_energy(mass, velocity)
    return 0.5 * mass * velocity^2
end

function mechanical_work(force, distance, angle)
    return force * distance * cos(angle)
end

# FLIGHT DYNAMICS

function calculate_net_force(mass, acceleration)
    mass > 0 || throw(ArgumentError("mass must be positive"))
    return force(mass, acceleration)
end

end