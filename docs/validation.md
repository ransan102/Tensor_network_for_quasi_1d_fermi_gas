# Validation Notes (to build out)

- Non-interacting limit (`alpha = 0`): compare TN observables to exact Fermi–Dirac sums on the PBC momentum grid `k_n = 2π n / (L a)`.
- Convergence knobs: `tau` (halve to check Trotter error), `maxdim` (increase to track entanglement growth).
- Interaction range: mainline uses `R_max^phys = 1.0` (`R_max^sites = 10`); increasing the cutoff is a convergence test, not a default change.
- High-T sanity: for symmetric `μ`, expect `⟨n_i⟩ ≈ 1/2` and near-translational invariance.
