# Output Format (suggested)

For a single run, store a JSON with:
- `params`: `L, a, t, alpha, Rmax_phys, Rmax_sites, mu, beta_grid, tau, maxdim, cutoff`.
- `beta`, `E`, `N`, `Kexp`, `logZ`, `Omega`.
- Optional: `Vr` table used for the run.

Drivers are provided as skeletons; adapt the serialization as needed (e.g., `JSON.print`).
