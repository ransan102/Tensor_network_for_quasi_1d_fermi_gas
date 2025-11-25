#!/usr/bin/env julia
import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using PaperTensor
using Printf

params = ModelParams(
    L=10,
    alpha=1.0,
    mu=0.0,
    beta_max=0.2,
    beta_grid=[0.0, 0.1, 0.2],
    tau=0.05,
    maxdim=200,
    cutoff=1e-8,
)

println("Building potential table …")
Vr = compute_Vr(params)

println("Building MPOs on physical chain …")
phys_sites = build_phys_sites(params)
mpo_Hkin = build_Hkin_mpo(params, phys_sites)
mpo_Hint = build_Hint_mpo_direct(params, phys_sites, Vr)
mpo_N = build_N_mpo(params, phys_sites)
mpo_K = build_K_mpo(params, phys_sites, Vr)

println("Preparing purification chain …")
pur_sites = build_purification_sites(params)
psi0 = initial_purified_state(params, pur_sites)
mpo_H_pur = lift_H_to_purification(params, pur_sites; Vr=Vr)
mpo_K_pur = lift_K_to_purification(params, pur_sites; Vr=Vr)
mpo_N_pur = lift_N_to_purification(params, pur_sites)

evo_params = ImagTimeParams(params.tau, params.maxdim, params.cutoff, 4, :TDVP)

println("Imaginary-time evolution …")
psiβ, result = imag_time_evolve!(psi0, mpo_K_pur, params, evo_params; mpo_H=mpo_H_pur, mpo_N=mpo_N_pur)
compute_logZ_and_Omega!(result, params)

println("\nβ-grid results:")
for (β, E, N, Kexp, Ω) in zip(result.beta, result.E, result.N, result.Kexp, result.Omega)
    Ωstr = isnan(Ω) ? "NaN" : @sprintf("%.6f", Ω)
    @printf("β=%6.3f  E=%12.6f  N=%10.6f  K=%12.6f  Ω=%s\n", β, E, N, Kexp, Ωstr)
end
