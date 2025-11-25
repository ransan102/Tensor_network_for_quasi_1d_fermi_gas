#!/usr/bin/env julia
import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using PaperTensor
using JSON

mus = [-1.0, 0.0, 1.0]
beta_grid = [0.0, 0.5, 1.0, 1.5]

function run_for_mu(mu; L=20, alpha=1.0)
    params = ModelParams(
        L=L,
        alpha=alpha,
        mu=mu,
        beta_max=maximum(beta_grid),
        beta_grid=beta_grid,
        tau=0.05,
        maxdim=200,
        cutoff=1e-8,
    )
    Vr = compute_Vr(params)
    pur_sites = build_purification_sites(params)
    psi0 = initial_purified_state(params, pur_sites)
    mpo_H_pur = lift_H_to_purification(params, pur_sites; Vr=Vr)
    mpo_K_pur = lift_K_to_purification(params, pur_sites; Vr=Vr)
    mpo_N_pur = lift_N_to_purification(params, pur_sites)
    evo_params = ImagTimeParams(params.tau, params.maxdim, params.cutoff, 4, :TDVP)
    psiβ, result = imag_time_evolve!(psi0, mpo_K_pur, params, evo_params; mpo_H=mpo_H_pur, mpo_N=mpo_N_pur)
    compute_logZ_and_Omega!(result, params)
    return result
end

out = Dict{String, Any}()
for mu in mus
    res = run_for_mu(mu)
    out[string(mu)] = Dict(
        "beta" => res.beta,
        "E" => res.E,
        "N" => res.N,
        "Kexp" => res.Kexp,
        "logZ" => res.logZ,
        "Omega" => res.Omega,
    )
end

open(joinpath(@__DIR__, "scan_mu_T.json"), "w") do io
    JSON.print(io, out)
end

println("Wrote scan results to scripts/scan_mu_T.json.")
