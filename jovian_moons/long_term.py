"""1,000-year means for irregular moons, starting at the 2025 catalog epoch.

This is a forward integration of the rounded master-catalog elements, not
an extrapolation of the short-arc ephemeris used for orbit fitting.
"""

import ctypes as ct
import json
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .config import EPHEMERIS_DIR
from .dynamics import EPOCH_COMMON_JD, ROT_EQ_TO_ECL
from .integration import AU_KM, GAL_GM, GM_JUP, J2R2_JUP, KM3S2_TO_AU3D2, POLE, _E1, _E2

YEARS = 1000.0
J4R4_JUP = -0.000587 * (71492.0 / AU_KM)**4
# Circular equatorial Galileans at the 2025 epoch (gal.bsp). The catalog
# used these initial phases and rates, not the short-arc fits in integration.
# Columns: GM, radius (au), phase (rad), mean motion (rad/day).
_GALILEANS = np.array([
    [GAL_GM[0], 0.002819649339974237, -2.446208603530588, 3.5507335048428494],
    [GAL_GM[1], 0.004487284522914286, -0.026680960914757572, 1.7681309174157707],
    [GAL_GM[2], 0.0071547117218089705, -0.4015625055765331, 0.8783690092148156],
    [GAL_GM[3], 0.01258700223338141, 2.4061972069069246, 0.37642377595245263],
])


def el_to_icrf(moon: dict) -> tuple[np.ndarray, np.ndarray]:
    """J2000 ecliptic elements -> Jupiter system relative ICRF (au, au/day)."""
    a, e = moon["a_mkm"] * 1e6 / AU_KM, moon["e"]
    inc, om, w, M = np.radians([moon[k] for k in ("i_deg", "om_deg", "w_deg", "M_deg")])
    if (not np.isfinite([a, e, inc, om, w, M]).all()
            or not (a > 0 and 0 <= e < 1 and 0 <= inc <= np.pi)):
        raise ValueError(f"Invalid orbital elements for {moon.get('name', 'candidate')}")

    E = M
    for _ in range(14):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    if abs(E - e * np.sin(E) - M) > 1e-12:
        raise ValueError(f"Kepler solver did not converge for {moon.get('name', 'candidate')}")
    n = np.sqrt(GM_JUP / a**3)
    xo, yo = a * (np.cos(E) - e), a * np.sqrt(1.0 - e**2) * np.sin(E)
    vxo = -a * n * np.sin(E) / (1.0 - e * np.cos(E))
    vyo = a * n * np.sqrt(1.0 - e**2) * np.cos(E) / (1.0 - e * np.cos(E))
    cO, sO, cw, sw, ci, si = np.cos(om), np.sin(om), np.cos(w), np.sin(w), np.cos(inc), np.sin(inc)
    P = np.array([cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si])
    Q = np.array([-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si])
    return ROT_EQ_TO_ECL.T @ (xo * P + yo * Q), ROT_EQ_TO_ECL.T @ (vxo * P + vyo * Q)


def _integrate(outer, states):
    n = len(states)
    stats = np.empty((n, 19))

    def buffer(*shape):
        return np.ctypeslib.ndpointer(dtype=np.float64, shape=shape, flags="C_CONTIGUOUS")

    with TemporaryDirectory() as tmp:
        lib = Path(tmp) / "long_term.so"
        source = Path(__file__).with_suffix(".c")
        try:
            subprocess.run(["cc", "-std=c99", "-O3", "-fPIC", "-shared", str(source),
                            "-o", str(lib), "-lm"], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise RuntimeError("Building the 1,000-year integrator requires a C99 compiler (cc)") from exc
        integrate = ct.CDLL(str(lib)).run_irregular_mean
        integrate.argtypes = [ct.c_int, ct.c_double, buffer(5, 7), buffer(3, 3), buffer(4, 4),
                              ct.c_double, ct.c_double, buffer(n, 2, 3), buffer(n, 19)]
        integrate.restype = ct.c_int
        status = integrate(n, YEARS, outer, np.array([POLE, _E1, _E2]), _GALILEANS,
                           J2R2_JUP, J4R4_JUP, states, stats)
    return status, stats


def _record(moon, stats):
    (a, e, e_min, e_max, ie, ie_min, ie_max, ij, ij_min, ij_max, q_min, Q_max,
     hk, w_min, w_max, lib_frac, dOm, dw, min_jup) = stats.tolist()
    period = math.tau * math.sqrt((a * 1e6 / AU_KM)**3 / GM_JUP)
    # Signed periods from unwrapped angles. Suppress poorly sampled drifts
    # and periapse periods when omega stays in one Kozai libration window.
    node = round(360.0 * YEARS / dOm, 1) if abs(dOm) > 10 else None
    peri = round(360.0 * YEARS / dw, 1) if abs(dw) > 10 and lib_frac < 0.90 else None
    return dict(
        name=moon["name"], source=moon["source"], group=moon["group"], subgroup=moon.get("subgroup"),
        n_opp=moon["n_opp"], n_obs=moon["n_obs"], H_V=moon["H_V"], status=0,
        a_mean_mkm=round(a, 4), P_mean_days=round(period, 2),
        e_mean=round(e, 4), e_min=round(e_min, 4), e_max=round(e_max, 4),
        i_ecl_mean_deg=round(ie, 2), i_ecl_min_deg=round(ie_min, 2), i_ecl_max_deg=round(ie_max, 2),
        i_jorb_mean_deg=round(ij, 2), i_jorb_min_deg=round(ij_min, 2), i_jorb_max_deg=round(ij_max, 2),
        i_eq_mean_deg=None, i_eq_min_deg=None, i_eq_max_deg=None,
        q_min_mkm=round(q_min, 3), Q_max_mkm=round(Q_max, 3), hk_mean=round(hk, 4),
        w_jorb_min_deg=round(w_min, 1), w_jorb_max_deg=round(w_max, 1),
        kozai_lib_frac=round(lib_frac, 3), P_node_yr=node, P_peri_yr=peri,
        min_jup_mkm=round(min_jup, 3), a_osc_mkm=moon["a_mkm"], e_osc=moon["e"],
        i_ecl_osc_deg=moon["i_deg"], diameter_km=moon["diameter_km"], diameter_src=moon["diameter_src"],
    )


def compute_means(moons: list[dict]) -> list[dict]:
    """Return 1,000-year catalog rows in input order; reject the batch on instability."""
    if not moons:
        return []
    system = json.loads((EPHEMERIS_DIR / "outer_system_2025.json").read_text())
    bodies = system["bodies"]
    names = ["Sun+Inner", "JupSys", "Saturn", "Uranus", "Neptune"]
    if system["epoch_jdtdb"] != EPOCH_COMMON_JD or [b["name"] for b in bodies] != names:
        raise ValueError("Expected the catalog's 2025 outer-system ephemeris")
    outer = np.array([[b["gm"] * KM3S2_TO_AU3D2, *b["pos"], *b["vel"]] for b in bodies])
    if outer[1, 0] != GM_JUP:
        raise ValueError("Inconsistent Jupiter system GM")
    for moon in moons:
        if moon["epoch_jdtdb"] != EPOCH_COMMON_JD or moon["group"] in ("Inner", "Galilean"):
            raise ValueError(f"Expected a 2025 irregular orbit for {moon['name']}")
    states = np.array([el_to_icrf(moon) for moon in moons])
    status, stats = _integrate(outer, states)
    if status < 0:
        raise MemoryError("Unable to allocate 1,000-year integration statistics")
    if status:
        raise ValueError(f"Unstable orbit during 1,000-year integration: {moons[status - 1]['name']}")
    if not np.isfinite(stats).all():
        raise ValueError("Non-finite 1,000-year orbital elements")
    return [_record(moon, row) for moon, row in zip(moons, stats)]
