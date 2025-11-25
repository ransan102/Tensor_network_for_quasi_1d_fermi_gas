# Julia Environment

- Activate from repo root:
  ```julia
  using Pkg
  Pkg.activate(".")
  Pkg.instantiate()
  ```
- Project dependencies: `ITensors`, `SpecialFunctions`, `JSON` (see `Project.toml`).
- Keep `Project.toml` in sync with code; commit `Manifest.toml` when you generate one locally.
- Python tooling lives in `.venv` (created separately); it is unrelated to the Julia project.
