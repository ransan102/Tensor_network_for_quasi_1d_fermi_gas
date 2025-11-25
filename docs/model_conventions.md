# Model Conventions (fixed)

- 1D spinless fermions on a ring (PBC) with lattice spacing `a = 0.1`.
- Hopping `t = 50` → effective mass `m* = 1` (via dispersion expansion near k=0).
- Hamiltonian:
  \[
  H_\text{kin} = -t \sum_i (c_i^\dagger c_{i+1} + c_{i+1}^\dagger c_i),\quad c_{L+1}\equiv c_1
  \]
  \[
  H_\text{int} = \tfrac12 \sum_{i\neq j} V(|i-j|a)\, n_i n_j,\quad n_i = c_i^\dagger c_i
  \]
- Interaction truncation: `R_max^phys = 1.0` → `R_max^sites = 10`; `V_0 = 0`, `V_r=0` for `r > 10`.
- Grand-canonical generator: `K = H_kin + H_int - μ N`.
