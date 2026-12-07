module Integrators

export euler_cooling

function euler_cooling(T0, T_ambient, k, duration, dt)

    @assert dt > 0
    @assert duration >= 0
    @assert k >= 0
    @assert k * dt <= 1

    times = collect(0.0:dt:duration)

    temperatures = zeros(length(times))
    temperatures[1] = T0

    for i in 2:length(times)

        previous = temperatures[i - 1]

        derivative = -k * (previous - T_ambient)

        temperatures[i] = previous + dt * derivative

    end

    return times, temperatures

end

end