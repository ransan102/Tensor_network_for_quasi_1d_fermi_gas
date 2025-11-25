"""
Numerical reconstruction of log Z(β) and Ω(β, μ) from ⟨K⟩(β).
"""
function compute_logZ_and_Omega!(result::FiniteTResult, params::ModelParams)
    β = result.beta
    K = result.Kexp
    n = length(β)
    n == length(K) || throw(ArgumentError("beta and Kexp must have same length"))

    result.logZ[1] = params.L * log(2.0)
    result.Omega[1] = NaN

    for k in 2:n
        Δβ = β[k] - β[k - 1]
        Δβ >= 0 || throw(ArgumentError("beta grid must be non-decreasing"))
        Kavg = 0.5 * (K[k] + K[k - 1])
        result.logZ[k] = result.logZ[k - 1] - Kavg * Δβ
        result.Omega[k] = -(1.0 / β[k]) * result.logZ[k]
    end
    return result
end
