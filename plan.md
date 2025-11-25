Got it, that makes sense — you want the *full* updated plan, not a diff. Here’s a complete `PLAN.md` incorporating **all** your constraints:

* PBC
* (a = 0.1)
* (m^* = 1 \Rightarrow t = 50)
* New analytic (V(z))
* Physical cutoff (R_\text{max}^\text{phys} = 3\Rightarrow R_\text{max}^\text{sites}=30)
* Julia project environment for reproducibility

You can copy-paste this as `PLAN.md` in your repo.

---

````markdown
# Project Plan: Finite-Temperature TN Simulation of 1D Quasi-Dipolar Fermi Gas

## 0. Global Assumptions and Conventions

These are **fixed** for the whole project unless explicitly changed later. Do not modify arbitrarily.

### 0.1 Physics Model

- **Model type**: 1D spinless fermions on a lattice (grand-canonical ensemble).

- **Lattice**:
  - Number of physical sites: `L`.
  - Lattice spacing:
    \[
    a = 0.1.
    \]
  - **Boundary conditions**: **Periodic boundary conditions (PBC)** in real space.

- **Real-space Hamiltonian**:
  - Fermion operators at site \(i\): \(c_i, c_i^\dagger\).
  - Density: \(n_i = c_i^\dagger c_i\).
  - Kinetic term:
    \[
    H_\text{kin} = -t \sum_{i=1}^{L} 
      \left(c_i^\dagger c_{i+1} + c_{i+1}^\dagger c_i\right),
    \]
    with \(c_{L+1} \equiv c_1\) (PBC).
  - Quasi-1D dipolar interaction (density–density):
    \[
    H_\text{int} = \frac{1}{2} \sum_{i\neq j} V(|i-j|a)\, n_i n_j.
    \]
  - Grand-canonical generator:
    \[
    K = H_\text{kin} + H_\text{int} - \mu \sum_{i=1}^L n_i.
    \]

### 0.2 Interaction Potential and Cutoff

- **Continuum potential** (fixed analytic form):
  \[
  V(z) = \alpha\left( |z| 
    - e^{z^2/2}\sqrt{\frac{\pi}{2}}(1+z^2)\,\mathrm{erfc}\left(\frac{z}{\sqrt{2}}\right)
  \right),
  \]
  where:
  - \(z \in \mathbb{R}\) is the continuous longitudinal coordinate,
  - \(\alpha\) is the interaction strength.

- **Physical cutoff distance** (in same units as \(z\)):
  \[
  R_\text{max}^\text{phys} = 3.
  \]

- **Lattice cutoff in number of spacings**:
  \[
  R_\text{max}^\text{sites}
  = \frac{R_\text{max}^\text{phys}}{a}
  = \frac{3}{0.1} = 30.
  \]

- **Discrete interaction coefficients**:
  - For an integer separation \(r = |i-j|\) (distance on the ring; see below for PBC distance convention),
    \[
    V_r = V(r a), \quad r = 1,2,\dots,R_\text{max}^\text{sites} (=30).
    \]
  - For \(r > R_\text{max}^\text{sites}\), we **set**
    \[
    V_r = 0.
    \]
  - We set
    \[
    V_0 = 0
    \]
    (no on-site interaction).

- **Distance convention under PBC**:
  - For sites \(i,j\in\{1,\dots,L\}\),
    \[
    r = \min\big(|i-j|,\; L - |i-j|\big)
    \]
    and we use \(V_r\) with this \(r\).

### 0.3 Dispersion and Effective Mass

For NN hopping with spacing \(a\), the dispersion is:
\[
\varepsilon(k) = -2t\cos(ka).
\]

Expand near \(k=0\):
\[
\varepsilon(k) \approx -2t + t a^2 k^2 \equiv \text{const} + \frac{k^2}{2m^*}.
\]

Thus:
\[
\frac{1}{2m^*} = t a^2 \quad \Rightarrow \quad m^* = \frac{1}{2 t a^2}.
\]

We **fix** the effective mass to
\[
m^* = 1.
\]

With \(a = 0.1\), this sets:
\[
t = \frac{1}{2 a^2} = \frac{1}{2\times 0.01} = 50.
\]

So:
- **Default hopping**: `t = 50.0`.
- Any change of `t` must be explicitly documented, because it changes the effective mass.

### 0.4 Tensor Network and Algorithm

- Tensor network library: **ITensors.jl**.
- Local site type: **Fermion** (use ITensor’s fermionic sites, not manual Jordan–Wigner).
- Finite-temperature method: **purification + imaginary-time evolution** in the grand-canonical ensemble.
- Boundary conditions in TN:
  - Underlying physics is PBC.
  - MPO/MPS structures must be compatible with PBC (e.g. MPO on ring; exact technical implementation left to code, but PBC must be respected when including the L–1 bond and long-range terms).

### 0.5 Units

- \(\hbar = 1.\)
- Length in units of \(a = 0.1\).
- Energies in units of \(t\) (with default \(t = 50\)).
- Temperature: \(T = 1/\beta\) in the same units.

---

## 0.6 Julia Environment and Reproducibility

We use a **Julia project environment** so that the code runs identically on any device.

- The project root contains:
  - `Project.toml`
  - `Manifest.toml`

### Workflow (for all users)

1. Clone the repository.
2. In a Julia REPL:
   ```julia
   ] activate .
   ] instantiate
````

3. Dependencies are added via:

   ```julia
   ] add ITensors SpecialFunctions
   ```

   (and others as needed).
4. Always commit both `Project.toml` and `Manifest.toml`.

Environment usage is documented in `docs/environment.md`.

---

## 1. Subproject Overview

We split the work into parallelizable subprojects:

1. **P1 – Model Specification & Parameter Conventions**
2. **P2 – Continuum → Lattice Mapping and Potential Table**
3. **P3 – Hamiltonian and MPO Construction (K-operator, PBC)**
4. **P4 – Fermionic Site Set and Purified Initial State**
5. **P5 – Imaginary-Time Evolution Engine**
6. **P6 – Thermodynamic Quantities: log Z and Ω(μ,T)**
7. **P7 – Validation, Benchmarks, and Diagnostics**
8. **P8 – High-Level Driver Scripts and Parameter Scans**
9. **P0 – Julia Environment Setup and Maintenance (cross-cutting)**

Each subproject has clear inputs/outputs and can be developed in parallel.

---

## 2. P1 – Model Specification & Parameter Conventions

**Goal**: Centralize all model parameters and conventions.

### Tasks

Create `src/ModelParams.jl` defining:

```julia
struct ModelParams
    L::Int                     # number of physical sites
    a::Float64                 # lattice spacing (fixed default 0.1)
    t::Float64                 # hopping amplitude (default 50.0 => m* = 1)
    alpha::Float64             # interaction strength in V(z)
    Rmax_phys::Float64         # physical cutoff distance (default 3.0)
    Rmax_sites::Int            # lattice cutoff in sites (default Int(round(Rmax_phys/a)))
    mu::Float64                # chemical potential
    beta_max::Float64          # maximum inverse temperature
    beta_grid::Vector{Float64} # β's where observables are stored (monotone increasing)
    tau::Float64               # imaginary-time step
    maxdim::Int                # maximum MPS bond dimension
    cutoff::Float64            # truncation cutoff (SVD)
    use_exponential_fit::Bool  # placeholder (false for this project)
    Nexp::Int                  # placeholder for exponential fit (unused)
end
```

* **Default values**:

  * `a = 0.1`
  * `t = 50.0`
  * `Rmax_phys = 3.0`
  * `Rmax_sites = Int(round(Rmax_phys / a))` → default `30`
  * `use_exponential_fit = false`

Create `docs/model_conventions.md` explaining:

* PBC.
* Relation between `t`, `a`, and (m^*).
* Relationship between `Rmax_phys` and `Rmax_sites`.
* Discrete interaction (V_r = V(r a)).

---

## 3. P2 – Continuum → Lattice Mapping and Potential Table

**Goal**: Implement the analytic mapping from (V(z)) to discrete (V_r) for all (r) with (r a \le R_\text{max}^\text{phys}).

### Tasks

1. **Define V(z)** (analytic) in code and docs:

   [
   V(z) = \alpha\left( |z|

   * e^{z^2/2}\sqrt{\frac{\pi}{2}}(1+z^2),\mathrm{erfc}\left(\frac{z}{\sqrt{2}}\right)
     \right).
     ]

   * Use `SpecialFunctions.erfc` for the complementary error function.

   * `alpha` comes from `ModelParams`.

2. **Discrete potential V_r**:

   * Let `Rmax_sites = params.Rmax_sites`.
   * For all integer `r = 1:Rmax_sites`:
     [
     V_r = V(r a), \quad a = 0.1.
     ]
   * For `r > Rmax_sites`, we define (V_r = 0) (not stored).
   * Store `Vr` as `Vector{Float64}` with `length(Vr) == Rmax_sites`.

3. **Module & API**: `src/PotentialTable.jl`

   * `compute_Vr(params::ModelParams) -> Vector{Float64}`

     * Uses `params.alpha`, `params.a`, `params.Rmax_sites`.
   * Optional I/O:

     * `save_Vr(params, Vr, path::String)`
     * `load_Vr(path::String) -> (params_like, Vr)`

4. **Documentation**: `docs/potential_truncation.md`

   * State clearly:

     * Physical cutoff is (R_\text{max}^\text{phys} = 3).
     * With (a = 0.1), this is `Rmax_sites = 30`.
     * Tails with (r a > 3) are neglected by design in this project.

---

## 4. P3 – Hamiltonian and MPO Construction (K-operator, PBC)

**Goal**: Build MPOs for (H_\text{kin}), (H_\text{int}), (N), and (K) using fermionic sites and PBC.

### Tasks

1. **Physical site set**: `src/Sites.jl`

   * `build_phys_sites(params::ModelParams) -> site_set`

     * Use ITensor’s `Fermion` site type (local states |0>, |1>).
     * Indices: `1,2,...,L`.
     * PBC is handled via Hamiltonian terms, not via special site types.

2. **Kinetic term MPO with PBC**: `src/HamiltonianMPO.jl`

   * `build_Hkin_mpo(params, sites) -> mpo_Hkin`

     * Implements:
       [
       H_\text{kin} = -t\sum_{i=1}^{L}
       (c_i^\dagger c_{i+1} + c_{i+1}^\dagger c_i),
       ]
       with (c_{L+1} \equiv c_1).
     * Use fermionic `AutoMPO` (or equivalent) to include:

       * Terms for `i = 1...L-1`.
       * Additional term connecting `L` and `1`.

3. **Interaction term MPO with cutoff**:

   * Using `Vr` from P2:

     * `build_Hint_mpo_direct(params, sites, Vr) -> mpo_Hint`

       * Implements:
         [
         H_\text{int} = \frac{1}{2}\sum_{i\neq j} V_{r(i,j)} n_i n_j,
         ]
         where
         [
         r(i,j) = \min(|i-j|, L - |i-j|),
         \quad
         V_{r} = 0 \text{ if } r > R_\text{max}^\text{sites}.
         ]
       * Constraints:

         * Use `n_i = c_i^\dagger c_i`.
         * Only include (r = 1,2,\dots,R_\text{max}^\text{sites}) (for this project, 1–30).
         * Ensure each **unordered** pair (i,j) is counted exactly once (consistent with 1/2 factor).

   * Exponential fit path:

     * `use_exponential_fit` remains in `ModelParams` but **must be false** for this project.
     * No exponential-based MPO is required for the current scope.

4. **Number operator MPO**:

   * `build_N_mpo(params, sites) -> mpo_N`, with:
     [
     N = \sum_{i=1}^L n_i.
     ]

5. **Grand-canonical generator MPO**:

   * `build_K_mpo(params, sites, mpo_Hkin, mpo_Hint, mpo_N) -> mpo_K`

     * Implements:
       [
       K = H_\text{kin} + H_\text{int} - \mu N.
       ]
     * May use:

       * Combined AutoMPO definition, or
       * Sum of MPOs.

---

## 5. P4 – Fermionic Site Set and Purified Initial State

**Goal**: Define the purification chain (physical + ancilla) and construct the (\beta=0) purified state MPS.

### Design choice (fixed, no ambiguity)

* Purification chain has **2L** sites with interleaving:
  [
  [p_1, a_1, p_2, a_2, \dots, p_L, a_L].
  ]

### Tasks

1. **Purification site set**: `src/PurificationSites.jl`

   * `build_purification_sites(params::ModelParams) -> site_set`

     * For each physical site (i):

       * Define a fermion site for (p_i).
       * Define a fermion site for (a_i).
     * All 2L sites are ITensor `Fermion` sites.

   * Provide helper functions:

     * `phys_site_index(i) = 2i - 1`
     * `anc_site_index(i)  = 2i`.

2. **Initial purified state**: `src/PurificationInitialState.jl`

   * Local purified state at site (i):
     [
     |\phi\rangle_{(i)} =
     \frac{1}{\sqrt{2}}\left(
     |0\rangle_{p_i}|0\rangle_{a_i} +
     |1\rangle_{p_i}|1\rangle_{a_i}
     \right).
     ]

   * Global state:
     [
     |\Psi(0)\rangle = \bigotimes_{i=1}^L |\phi\rangle_{(i)}.
     ]

   * Function:

     * `initial_purified_state(params, pur_sites) -> MPS`

       * Returns normalized MPS in canonical form.

3. **Documentation**: `docs/purification_scheme.md`

   * Show that tracing out ancilla yields:
     [
     \rho_\text{phys}(0) = \frac{1}{2^L} I,
     ]
     i.e. the maximally mixed (infinite-temperature) state for the physical system.

---

## 6. P5 – Imaginary-Time Evolution Engine

**Goal**: Evolve the purified state in imaginary time with the grand-canonical generator (K), to build thermal states at various (\beta).

### Design choice

* Evolve **only physical degrees of freedom** with the operator (K); ancillas are spectators:
  [
  |\Psi(\beta+\tau)\rangle \propto
  \left(e^{-\frac{\tau}{2}K} \otimes I_\text{anc}\right)
  |\Psi(\beta)\rangle.
  ]
* Use an MPO-based imaginary-time evolution algorithm (e.g. TEBD or TDVP) compatible with PBC.

### Tasks

1. **Lift K to the purification chain**: `src/PurificationHamiltonian.jl`

   * `lift_K_to_purification(params, mpo_K_phys, pur_sites) -> mpo_K_pur`

     * Builds an MPO acting as `K` on physical sites (indices 1,3,5,...,2L-1) and as identity on ancilla sites (indices 2,4,...,2L).

2. **Evolution parameter struct**: `src/ImagTimeEvo.jl`

   ```julia
   struct ImagTimeParams
       tau::Float64
       maxdim::Int
       cutoff::Float64
       num_sweeps::Int
       method::Symbol  # e.g. :TEBD or :TDVP
   end
   ```

3. **Imaginary-time evolution routine**:

   * Define:

     ```julia
     imag_time_evolve!(
         psi::MPS,
         mpo_K_pur::MPO,
         params::ModelParams,
         evo_params::ImagTimeParams
     ) -> FiniteTResult
     ```
   * Logic:

     1. Start at β = 0 with `psi = initial_purified_state`.
     2. For each target β_k in `params.beta_grid` (β_1 = 0, β_n ≤ β_max):

        * Apply imaginary-time evolution in steps of `τ` until β ≈ β_k.
        * After each step:

          * Normalize `psi`.
          * Truncate with `(maxdim, cutoff)`.
        * At β_k:

          * Measure (\langle H\rangle_{\beta_k}), (\langle N\rangle_{\beta_k}), (\langle K\rangle_{\beta_k}).
          * Store in result object.

4. **Result container**: `src/FiniteTResult.jl`

   ```julia
   struct FiniteTResult
       beta::Vector{Float64}
       E::Vector{Float64}      # <H>_β
       N::Vector{Float64}      # <N>_β
       Kexp::Vector{Float64}   # <K>_β = <H - μN>_β
       logZ::Vector{Float64}   # to be filled in P6
       Omega::Vector{Float64}  # to be filled in P6
   end
   ```

5. **Measurement helpers**:

   * In `ImagTimeEvo.jl` or a dedicated file:

     * `measure_E_N_K(psi::MPS, mpo_H::MPO, mpo_N::MPO, mpo_K::MPO) -> (E, N, Kexp)`.

6. **Documentation**: `docs/imag_time_evo.md`

   * Explain:

     * β-grid.
     * Relationship between `τ` and Trotter/TDVP error.
     * Entanglement growth and choice of `maxdim`.

---

## 7. P6 – Thermodynamic Quantities: log Z and Ω(μ,T)

**Goal**: From (\langle K \rangle(\beta)), reconstruct (\ln Z(\beta)) and (\Omega(\beta,\mu)).

### Tasks

1. **Reconstruction of log Z(β)**:

   * Use:
     [
     \frac{d}{d\beta} \ln Z(\beta) = -\langle K \rangle_\beta.
     ]
   * Initial condition (maximally mixed at β=0):
     [
     Z(0) = \operatorname{Tr} I = 2^L ;\Rightarrow;
     \ln Z(0) = L\ln 2.
     ]
   * For `beta = result.beta` with β_1 = 0, approximate:
     [
     \ln Z(\beta_k) = \ln Z(0) -
     \sum_{m=1}^{k-1}
     \frac{\langle K \rangle_{\beta_m} + \langle K \rangle_{\beta_{m+1}}}{2}
     (\beta_{m+1} - \beta_m).
     ]

2. **Grand potential Ω(β, μ)**:

   * For β > 0:
     [
     \Omega(\beta,\mu) = -\frac{1}{\beta} \ln Z(\beta).
     ]
   * Optionally define:
     [
     \omega(\beta,\mu) = \frac{\Omega(\beta,\mu)}{L}
     ]
     (intensive grand potential).

3. **Implementation**: `src/Thermodynamics.jl`

   * `compute_logZ_and_Omega!(result::FiniteTResult, params::ModelParams)`

     * Fills `result.logZ` and `result.Omega` in-place.

4. **Documentation**: `docs/thermo_reconstruction.md`

   * Explain:

     * Numerical integration scheme.
     * Possible error estimates (e.g., check with smaller β step sizes).

---

## 8. P7 – Validation, Benchmarks, and Diagnostics

**Goal**: Ensure that the implementation is correct and numerically controlled.

### Tasks

1. **Non-interacting limit (α = 0)**:

   * With `alpha = 0`, `H_int = 0`.
   * Exact thermodynamics given by free fermions with dispersion:
     [
     \varepsilon(k) = -2t\cos(ka),
     \quad
     k_n = \frac{2\pi n}{L a},; n = 0,\dots,L-1.
     ]
   * Build test scripts that:

     * Compare TN-computed `E(β,μ)/L` to exact sums over Fermi–Dirac distribution.
     * Compare TN-computed `N(β,μ)/L` to exact results.

2. **Convergence tests**:

   * For given `(alpha, mu, L, beta_max)`:

     * Vary `tau`: e.g. τ, τ/2.
     * Vary `maxdim`: e.g. 100, 200, 400.
   * Check differences in E(β), N(β), Ω(β); define tolerances (e.g. < 1% at β_max).

3. **Interaction range sanity**:

   * Document in `docs/validation.md` that:

     * The interaction is truncated at physical distance 3 → 30 sites.
     * If desired, one can temporarily increase `Rmax_phys` and `Rmax_sites` for a convergence test (but mainline uses 3 and 30).

4. **Basic sanity**:

   * At very small β (high T), verify:

     * `⟨n_i⟩ ≈ 1/2` for symmetric μ.
   * Check that observables are translationally invariant under PBC (within truncation error).

---

## 9. P8 – High-Level Driver Scripts and Parameter Scans

**Goal**: Provide user-facing entry points to run simulations and scans with the defined environment and parameters.

### Tasks

1. **Single-run driver**: `scripts/run_single.jl`

   High-level structure:

   1. Activate environment (optional if user does it manually):

      ```julia
      using Pkg
      Pkg.activate(".")
      Pkg.instantiate()
      ```
   2. Parse input (e.g. from TOML/JSON file) into a `ModelParams` instance, enforcing:

      * `a = 0.1` if not supplied.
      * `t = 50.0` if not supplied.
      * `Rmax_phys = 3.0`, and `Rmax_sites = Int(round(Rmax_phys/a))` (default 30).
   3. Compute `Vr = compute_Vr(params)`.
   4. Build physical sites and MPOs: `mpo_Hkin`, `mpo_Hint`, `mpo_N`, `mpo_K`.
   5. Build purification sites and initial state.
   6. Build `mpo_K_pur`.
   7. Run `imag_time_evolve!` to obtain `FiniteTResult`.
   8. Call `compute_logZ_and_Omega!`.
   9. Save results (e.g. JSON/HDF5) with all relevant parameters included.

2. **Parameter scan driver**: `scripts/scan_mu_T.jl`

   * Example: loop over a set of `μ` values and/or `beta_max` values.
   * For each parameter set, run the single-run pipeline.
   * Aggregate results into tables suitable for plotting (e.g. Ω/L vs μ, T).

3. **Output format**: `docs/output_format.md`

   * Specify:

     * File structure for run outputs:

       * Parameters: `L`, `a`, `t`, `alpha`, `Rmax_phys`, `Rmax_sites`, `mu`, etc.
       * Arrays: `beta`, `E`, `N`, `Kexp`, `logZ`, `Omega`.
   * Make sure units and conventions are stated.

---

## 10. P0 – Julia Environment Setup and Maintenance

**Goal**: Keep the environment consistent and documented.

### Tasks

* `docs/environment.md`:

  * How to:

    * `activate` and `instantiate` the environment.
    * Add new dependencies.
  * Policy:

    * Any new package must be added via project environment.
    * `Project.toml` and `Manifest.toml` must always be kept in sync with actual code requirements.

---

## 11. Parallel Work Allocation

* **P0**: Environment setup and docs.
* **P1**: `ModelParams`, global conventions.
* **P2**: `PotentialTable` (V_r).
* **P3**: `Sites` + `HamiltonianMPO` (H_kin, H_int, N, K with PBC).
* **P4**: Purification sites + initial state.
* **P5**: Imaginary-time evolution engine + `FiniteTResult`.
* **P6**: Thermodynamics reconstruction (logZ, Ω).
* **P7**: Validation suite.
* **P8**: Driver scripts and output formats.

All interfaces and conventions in this document are **authoritative** and should be followed exactly to avoid ambihuity.
