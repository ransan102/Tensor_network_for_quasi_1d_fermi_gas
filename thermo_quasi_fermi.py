"""Thermodynamics for a 1D quasi-Fermi gas using plan.md conventions.

The script computes:
1) Continuum interaction V(z) and its truncated lattice table V_r for r <= R_max^sites.
2) Grand-canonical thermodynamics (log Z, Omega, E, N, <K>) for the non-interacting
   reference gas with dispersion epsilon(k) = -2 t cos(k a) on a ring (PBC).

Defaults follow plan.md: a=0.1, t=50 -> m* = 1, R_max^phys = 3 -> R_max^sites = 30.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Iterable, List, Sequence


@dataclass
class ModelParams:
    L: int  # number of physical sites
    a: float = 0.1
    t: float = 50.0  # sets m* = 1 for a = 0.1
    alpha: float = 0.0  # interaction strength in V(z)
    Rmax_phys: float = 3.0
    mu: float = 0.0

    def __post_init__(self) -> None:
        self.Rmax_sites: int = int(round(self.Rmax_phys / self.a))
        if self.Rmax_sites <= 0:
            raise ValueError("Rmax_sites must be positive; check a and Rmax_phys.")
        if self.L <= 0:
            raise ValueError("L must be positive.")


def continuum_potential(z: float, alpha: float) -> float:
    """Analytic V(z) from plan.md."""
    z_abs = abs(z)
    z2 = z * z
    prefac = math.exp(z2 / 2.0) * math.sqrt(math.pi / 2.0) * (1.0 + z2)
    return alpha * (z_abs - prefac * math.erfc(z / math.sqrt(2.0)))


def discrete_potential(params: ModelParams) -> List[float]:
    """Return V_r for r=1..Rmax_sites (V_0 = 0, V_r=0 for r>Rmax_sites)."""
    return [continuum_potential((r + 0) * params.a, params.alpha) for r in range(1, params.Rmax_sites + 1)]


def k_grid(params: ModelParams) -> List[float]:
    """Momentum grid k_n = 2π n / (L a) with periodic boundary conditions."""
    factor = 2.0 * math.pi / (params.a * params.L)
    return [factor * n for n in range(params.L)]


def dispersion(k: float, params: ModelParams) -> float:
    """Tight-binding dispersion epsilon(k) = -2 t cos(k a)."""
    return -2.0 * params.t * math.cos(k * params.a)


def _log1p_exp_neg(x: float) -> float:
    """Stable log(1 + exp(-x)) used in the partition sum."""
    if x > 50.0:
        return math.exp(-x)
    if x < -50.0:
        return -x  # log(1 + exp(-x)) ≈ -x when x << 0
    return math.log1p(math.exp(-x))


def thermo_observables(params: ModelParams, betas: Iterable[float], mu: float | None = None) -> Dict[str, Sequence[float]]:
    """Compute log Z, Omega, E, N, <K> for each beta in betas (non-interacting gas).

    Omega is undefined at beta=0; the entry is set to float("nan").
    """
    chemical_potential = params.mu if mu is None else mu
    ks = k_grid(params)
    eps = [dispersion(k, params) for k in ks]

    beta_list = list(betas)
    logZ: List[float] = []
    Omega: List[float] = []
    N_vals: List[float] = []
    E_vals: List[float] = []
    Kexp: List[float] = []

    for beta in beta_list:
        if beta < 0:
            raise ValueError("beta must be non-negative.")

        if beta == 0:
            # Infinite-temperature limit: n_k = 1/2, log Z = L log 2.
            n_k = 0.5
            logZ_beta = params.L * math.log(2.0)
            N_beta = n_k * params.L
            E_beta = n_k * sum(eps)
            K_beta = E_beta - chemical_potential * N_beta
            Omega_beta = float("nan")
        else:
            N_beta = 0.0
            E_beta = 0.0
            logZ_beta = 0.0

            for eps_k in eps:
                x = beta * (eps_k - chemical_potential)
                if x > 50.0:
                    occ = 0.0
                elif x < -50.0:
                    occ = 1.0
                else:
                    occ = 1.0 / (1.0 + math.exp(x))
                N_beta += occ
                E_beta += eps_k * occ
                logZ_beta += _log1p_exp_neg(x)

            K_beta = E_beta - chemical_potential * N_beta
            Omega_beta = -(1.0 / beta) * logZ_beta

        logZ.append(logZ_beta)
        Omega.append(Omega_beta)
        N_vals.append(N_beta)
        E_vals.append(E_beta)
        Kexp.append(K_beta)

    return {
        "beta": beta_list,
        "logZ": logZ,
        "Omega": Omega,
        "N": N_vals,
        "E": E_vals,
        "Kexp": Kexp,
        "params": params,
        "Vr": discrete_potential(params),
    }


if __name__ == "__main__":
    # Example usage: non-interacting thermodynamics with defaults from plan.md.
    params = ModelParams(L=40, alpha=1.0, mu=0.0)
    betas = [0.0, 0.2, 0.5, 1.0, 2.0]
    results = thermo_observables(params, betas)

    for b, omega, n_tot in zip(results["beta"], results["Omega"], results["N"]):
        omega_str = "nan" if math.isnan(omega) else f"{omega:.6f}"
        print(f"beta={b:5.2f}  Omega={omega_str:>12}  N={n_tot:.3f}")
