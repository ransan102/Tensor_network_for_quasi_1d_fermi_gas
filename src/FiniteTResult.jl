"""
Container for finite-temperature observables sampled along a β-grid.
"""
struct FiniteTResult
    beta::Vector{Float64}
    E::Vector{Float64}
    N::Vector{Float64}
    Kexp::Vector{Float64}
    logZ::Vector{Float64}
    Omega::Vector{Float64}
end

"""
    FiniteTResult(beta_grid)

Allocate empty vectors sized to β-grid.
"""
function FiniteTResult(beta_grid::AbstractVector{<:Real})
    n = length(beta_grid)
    z = zeros(Float64, n)
    return FiniteTResult(collect(float.(beta_grid)), z, copy(z), copy(z), copy(z), copy(z))
end
