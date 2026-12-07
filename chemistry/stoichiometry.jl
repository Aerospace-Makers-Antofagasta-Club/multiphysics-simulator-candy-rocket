module Stoichiometry
export check_balance

function check_balance(A, coefficients)
    # Verify the atom conservation by linear algebra
    residual = A * coefficients
    return all(iszero, residual)

end

end