"""
Analytic quasi-1D interaction and its discrete table V_r = V(r a)
for r = 1..Rmax_sites. V_0 is set to zero by convention.
"""
function continuum_potential(z::Real, alpha::Real)
    zf = float(z)
    alpha_f = float(alpha)
    zabs = abs(zf)
    z2 = zf * zf
    prefac = exp(z2 / 2) * sqrt(pi / 2) * (1 + z2)
    return alpha_f * (zabs - prefac * erfc(zf / sqrt(2.0)))
end

"""
    compute_Vr(params::ModelParams) -> Vector{Float64}

Return [V_1, V_2, ..., V_Rmax] with Rmax = params.Rmax_sites.
"""
function compute_Vr(params::ModelParams)
    Rmax = params.Rmax_sites
    Vr = Vector{Float64}(undef, Rmax)
    for r in 1:Rmax
        Vr[r] = continuum_potential(r * params.a, params.alpha)
    end
    return Vr
end

"""
    save_Vr(params, Vr, path)

Save parameters relevant to V_r and the table itself as JSON.
"""
function save_Vr(params::ModelParams, Vr::AbstractVector, path::AbstractString)
    data = Dict(
        "a" => params.a,
        "alpha" => params.alpha,
        "Rmax_phys" => params.Rmax_phys,
        "Rmax_sites" => params.Rmax_sites,
        "Vr" => collect(Vr),
    )
    open(path, "w") do io
        JSON.print(io, data)
    end
    return path
end

"""
    load_Vr(path) -> Dict

Load a JSON file produced by `save_Vr`. Returns a Dict with fields and `Vr`.
"""
function load_Vr(path::AbstractString)
    open(path, "r") do io
        return JSON.parse(io)
    end
end
