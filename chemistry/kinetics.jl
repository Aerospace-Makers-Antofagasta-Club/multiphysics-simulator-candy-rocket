module Kinetics

export concentration, half_life

function concentration(C0, k, t)
    return C0 * exp(-k * t)
end

function half_life(k)
    return log(2) / k
end 

end