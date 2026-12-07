module HeatTransfer

export cooling_temperature

function cooling_temperature(T0, T_ambient, k, t)
    return T_ambient + (T0 - T_ambient) * exp(-k*t)
end

end