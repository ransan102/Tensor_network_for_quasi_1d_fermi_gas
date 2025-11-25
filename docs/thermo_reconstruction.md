# Thermodynamic Reconstruction

- Relation: `d/dβ log Z(β) = -⟨K⟩_β`, with `log Z(0) = L log 2` (maximally mixed state).
- Numerical rule (implemented in `compute_logZ_and_Omega!`):
  \[
  \log Z(\beta_k) = \log Z(\beta_{k-1}) - \tfrac12(\langle K\rangle_{\beta_k}+\langle K\rangle_{\beta_{k-1}})(\beta_k-\beta_{k-1}).
  \]
- Grand potential: `Ω(β, μ) = -(1/β) log Z(β)`; reported as `NaN` at β=0.
- β-grid spacing controls integration error; refine the grid to reduce it.
