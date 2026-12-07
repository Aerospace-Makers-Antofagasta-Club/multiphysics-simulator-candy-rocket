module Trajectory

export trajectory_data, calculate_trajectory

function trajectory_data(times, x, y)
    length(times) == length(x) == length(y) ||
        throw(DimensionMismatch("times, x, and y must have the same length"))

    return (
        time = times,
        horizontal = x,
        vertical = y
    )
end

function calculate_trajectory(
    times,
    initial_velocity_x,
    initial_velocity_y;
    initial_x = 0.0,
    initial_y = 0.0,
    acceleration_x = 0.0,
    acceleration_y = -9.81,
)
    all(t -> t >= 0, times) || throw(ArgumentError("times must be non-negative"))

    x = initial_x .+ initial_velocity_x .* times .+ 0.5 .* acceleration_x .* times .^ 2
    y = initial_y .+ initial_velocity_y .* times .+ 0.5 .* acceleration_y .* times .^ 2
    return trajectory_data(times, x, y)
end

end