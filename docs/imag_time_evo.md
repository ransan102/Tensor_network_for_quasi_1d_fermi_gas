# Imaginary-Time Evolution (Skeleton)

- Method: purification, evolve physical sites with `K = H_kin + H_int - μ N`; ancillas are spectators.
- β-grid: `params.beta_grid` (sorted, starts at 0, ends at `beta_max`).
- Time step: `tau`; choose small enough for Trotter/TDVP error control.
- Bond control: `maxdim`, `cutoff`.
- Implementation note: `imag_time_evolve!` currently provides the loop structure and measurements; insert TEBD/TDVP updates in the marked TODO section to apply `exp(-τ/2 K)` steps until each target β is reached.
- Measurements: use `measure_E_N_K` with MPOs on the purification chain.
