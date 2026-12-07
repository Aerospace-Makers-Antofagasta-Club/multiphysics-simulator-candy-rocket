module Uncertainty

using Statistics

export summarize_measurements, rmse

function summarize_measurements(values)

    @assert length(values) >= 2

    return (
        mean = mean(values),
        std = std(values),
        variance = var(values),
        minimum = minimum(values),
        maximum = maximum(values),
        median = median(values)
    )

end

function rmse(observed, predicted)

    @assert length(observed) == length(predicted)
    @assert !isempty(observed)

    return sqrt(mean((observed .- predicted).^2))

end

end