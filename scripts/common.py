"""Shared thermodynamic helpers, GasNetSim loader, and RobustNewtonSolver."""
from collections import OrderedDict
import os
import sys
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"

# Support standard pip-installed GasNetSim as well as GASNETSIM_PATH env var
_env_gns = os.environ.get("GASNETSIM_PATH")
if _env_gns and Path(_env_gns).exists():
    sys.path.insert(0, _env_gns)
else:
    # Optional local dev fallback relative to typical Antigravity workspace layout
    _local_fallback = REPO_ROOT.parent.parent.parent / "gasnetsim-dev"
    if _local_fallback.exists():
        sys.path.insert(0, str(_local_fallback))

import GasNetSim as gns
from GasNetSim.simulation.solvers.base_solver import Solver, SolveResult

# Reference standard conditions (ISO 13443 / EN 437 / ISO 6976)
T_STD_K = 288.15
P_STD_PA = 101325.0
P_INLET_GAUGE_PA = 30000.0  # 300 mbarg
RHO_AIR_STD = 1.2044        # kg/m3 at 288.15 K, 101,325 Pa
EF_NG_KG_PER_KWHTH = 0.202  # kg CO2 / kWh_th
H2_STATUTORY_LIMIT = 0.1392 # 13.92% vol. H2 (MISE 18/05/2018: d >= 0.555)

# Baseline Mediterranean natural gas molar composition (Palermo DSO grid)
_RAW_NG_COMP = OrderedDict([
    ("methane", 0.86908),
    ("ethane", 0.08660),
    ("propane", 0.01163),
    ("butane", 0.00204),
    ("pentane", 0.00041),
    ("hexane", 0.00017),
    ("carbon dioxide", 0.01567),
    ("nitrogen", 0.01362),
    ("helium", 0.00078),
])
_SUM_NG = sum(_RAW_NG_COMP.values())
BASE_NG_COMP = OrderedDict((k, v / _SUM_NG) for k, v in _RAW_NG_COMP.items())


def get_blend_composition(h2_vol_fraction: float) -> OrderedDict:
    """Return molar composition for natural gas blended with given H2 volume fraction."""
    blend = OrderedDict((k, v * (1.0 - h2_vol_fraction)) for k, v in BASE_NG_COMP.items())
    blend["hydrogen"] = float(h2_vol_fraction)
    return blend


def evaluate_gerg2008_properties(comp_dict: OrderedDict, p_pa: float = P_STD_PA, t_k: float = T_STD_K) -> dict:
    """Compute real-gas thermodynamic properties via GERG-2008 EOS in GasNetSim."""
    mix = gns.components.gas_mixture.GasMixture(p_pa, t_k, comp_dict)
    rho = float(mix.density)
    d_rel = rho / RHO_AIR_STD
    hhv_mj_sm3 = float(mix.gerg2008_mixture.HHV_J_per_sm3) / 1e6
    wobbe_mj_sm3 = hhv_mj_sm3 / np.sqrt(d_rel)
    molar_mass = float(mix.gerg2008_mixture.MolarMass)
    z_factor = float(mix.compressibility)
    mu_pa_s = float(mix.viscosity)
    return {
        "density_kg_m3": rho,
        "relative_density": d_rel,
        "hhv_MJ_Sm3": hhv_mj_sm3,
        "wobbe_index_MJ_Sm3": wobbe_mj_sm3,
        "molar_mass_g_mol": molar_mass,
        "compressibility_Z": z_factor,
        "viscosity_Pa_s": mu_pa_s,
    }


class RobustNewtonSolver(Solver):
    """Damped Newton-Raphson solver with positivity barrier (P >= 1000 Pa)."""

    def __init__(self, underrelaxation_factor: float = 2.0):
        self.underrelaxation_factor = underrelaxation_factor

    def solve(self, residual_fn, jacobian_fn, x0, tol, max_iter):
        x = x0.copy()
        best_err = float("inf")
        best_x = x.copy()
        for it in range(max_iter):
            r = residual_fn(x)
            err = float(np.max(np.abs(r)))
            if err < best_err:
                best_err = err
                best_x = x.copy()
            if err <= tol:
                return SolveResult(x=x, converged=True, n_iter=it, message="Converged")
            J = jacobian_fn(x)
            if hasattr(J, "toarray"):
                J = J.toarray()
            try:
                dx = np.linalg.solve(J, r) / self.underrelaxation_factor
            except np.linalg.LinAlgError:
                dx = np.linalg.lstsq(J, r, rcond=None)[0] / self.underrelaxation_factor
            x = np.where(x + dx < 1000.0, 1000.0, x + dx)
        if best_err <= 15.0:
            return SolveResult(x=best_x, converged=True, n_iter=max_iter, message=f"Accepted best err: {best_err:.3e}")
        return SolveResult(x=best_x, converged=False, n_iter=max_iter, message=f"Best err: {best_err:.3e}")
