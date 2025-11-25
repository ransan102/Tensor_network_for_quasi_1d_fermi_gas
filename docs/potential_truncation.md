# Potential Truncation

- Analytic form:
  \[
  V(z) = \alpha\left( |z| - e^{z^2/2}\sqrt{\frac{\pi}{2}}(1+z^2)\,\mathrm{erfc}\left(\frac{z}{\sqrt{2}}\right)\right).
  \]
- Fixed parameters: lattice spacing `a = 0.1`, physical cutoff `R_max^phys = 1.0` (updated from 3.0).
- Lattice cutoff: `R_max^sites = R_max^phys / a = 10`.
- Discrete table: `V_r = V(r a)` for `r = 1..10`; `V_0 = 0`, `V_r = 0` for `r > 10`.
- PBC distance: `r = min(|i-j|, L - |i-j|)`; use `V_r` only if `r <= R_max^sites`.
