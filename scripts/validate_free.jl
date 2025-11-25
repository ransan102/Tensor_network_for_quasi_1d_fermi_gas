#!/usr/bin/env julia
import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using PaperTensor
using Printf

# Small system and modest beta grid for a quick check
params = ModelParams(
    L=4,
    alpha=0.0,  # non-interacting
    mu=0.0,
    beta_max=0.05,
    beta_grid=[0.0, 0.05],
    tau=0.05,
    maxdim=200,
    cutoff=1e-8,
)

println("Non-interacting validation (α=0) against exact Fermi–Dirac sums")
Vr = compute_Vr(params) # all zeros when alpha=0

phys_sites = build_phys_sites(params)
pur_sites = build_purification_sites(params)
psi0 = initial_purified_state(params, pur_sites)
mpo_H_pur = lift_H_to_purification(params, pur_sites; Vr=Vr)
mpo_K_pur = lift_K_to_purification(params, pur_sites; Vr=Vr)
mpo_N_pur = lift_N_to_purification(params, pur_sites)
evo_params = ImagTimeParams(params.tau, params.maxdim, params.cutoff, 4, :TDVP)

# TN evolution
psiβ, tn_res = imag_time_evolve!(psi0, mpo_K_pur, params, evo_params; mpo_H=mpo_H_pur, mpo_N=mpo_N_pur)
compute_logZ_and_Omega!(tn_res, params)

# Exact reference
ex = exact_free_thermo(params)

@printf("%6s %14s %14s %14s %14s %14s\n", "β", "E_TN", "E_exact", "N_TN", "N_exact", "rel.err E")
for i in eachindex(params.beta_grid)
    β = params.beta_grid[i]
    Et = tn_res.E[i]
    Ee = ex.E[i]
    Nt = tn_res.N[i]
    Ne = ex.N[i]
    relE = Ee == 0 ? NaN : abs(Et - Ee) / abs(Ee)
    @printf("%6.3f %14.6f %14.6f %14.6f %14.6f %14.6f\n", β, Et, Ee, Nt, Ne, relE)
end

println("\n(logZ, Ω) comparison:")
@printf("%6s %14s %14s %14s %14s\n", "β", "logZ_TN", "logZ_exact", "Ω_TN", "Ω_exact")
for i in eachindex(params.beta_grid)
    β = params.beta_grid[i]
    lz_t = tn_res.logZ[i]
    lz_e = ex.logZ[i]
    om_t = tn_res.Omega[i]
    om_e = ex.Omega[i]
    @printf("%6.3f %14.6f %14.6f %14.6f %14.6f\n", β, lz_t, lz_e, om_t, om_e)
end
