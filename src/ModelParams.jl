"""
Model and evolution parameters following plan.md conventions.
The default `t=50` with `a=0.1` enforces the effective mass m* = 1.
"""
struct ModelParams
    L::Int
    a::Float64
    t::Float64
    alpha::Float64
    Rmax_phys::Float64
    Rmax_sites::Int
    mu::Float64
    beta_max::Float64
    beta_grid::Vector{Float64}
    tau::Float64
    maxdim::Int
    cutoff::Float64
    use_exponential_fit::Bool
    Nexp::Int
    function ModelParams(; L::Int,
                          a::Float64=0.1,
                          t::Float64=50.0,
                          alpha::Float64,
                          Rmax_phys::Float64=1.0,
                          Rmax_sites::Int=Int(round(Rmax_phys / a)),
                          mu::Float64,
                          beta_max::Float64,
                          beta_grid::Vector{Float64},
                          tau::Float64,
                          maxdim::Int,
                          cutoff::Float64,
                          use_exponential_fit::Bool=false,
                          Nexp::Int=0)
        L <= 0 && throw(ArgumentError("L must be positive"))
        a <= 0 && throw(ArgumentError("a must be positive"))
        t <= 0 && throw(ArgumentError("t must be positive"))
        Rmax_phys <= 0 && throw(ArgumentError("Rmax_phys must be positive"))
        Rmax_sites <= 0 && throw(ArgumentError("Rmax_sites must be positive"))
        beta_max <= 0 && throw(ArgumentError("beta_max must be positive"))
        tau <= 0 && throw(ArgumentError("tau must be positive"))
        maxdim <= 0 && throw(ArgumentError("maxdim must be positive"))
        cutoff <= 0 && throw(ArgumentError("cutoff must be positive"))
        issorted(beta_grid) || throw(ArgumentError("beta_grid must be sorted"))
        beta_grid[1] == 0 || throw(ArgumentError("beta_grid must start at 0"))
        beta_grid[end] <= beta_max + 1e-12 || throw(ArgumentError("beta_grid must end at or below beta_max"))

        new(L, a, t, alpha, Rmax_phys, Rmax_sites, mu, beta_max,
            beta_grid, tau, maxdim, cutoff, use_exponential_fit, Nexp)
    end
end
