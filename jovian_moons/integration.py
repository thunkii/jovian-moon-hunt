"""Jupiter-system force model and bulk propagation for the linkage search.

ICRF, AU, TDB days. The scalar force is also used by the DOP853 propagator.
"""

import math

import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline

AU_KM = 149597870.7
KM3S2_TO_AU3D2 = 86400.0**2 / AU_KM**3
GM_JUP = 126712764.1 * KM3S2_TO_AU3D2
# Order must match the splines in tide_table; Sun and Saturn dominate the search.
GM = (
    np.array(
        [132712440041.279, 37940584.8418, 5794556.4, 6836527.1, 403503.24, 324858.59, 42828.38, 22031.87]
    )
    * KM3S2_TO_AU3D2
)

# Jupiter J2 plus the orbit-averaged quadrupole of the Galilean satellites.
# Each equatorial ring contributes m_i a_i^2 / (2 M_system).
_RINGS = ((5959.9, 421800), (3202.7, 671100), (9887.8, 1070400), (7179.3, 1882700))
J2R2 = (0.0146966 * 71492**2 + sum(g * a**2 for g, a in _RINGS) / (2 * 126712764.1)) / AU_KM**2
_ra, _dec = np.deg2rad([268.057, 64.496])
POLE = np.array([np.cos(_ra) * np.cos(_dec), np.sin(_ra) * np.cos(_dec), np.sin(_dec)])


def tide_table(dyn, vectors):
    """Tabulate barycenter-relative perturbers as cubic polynomials on a uniform grid."""
    times = vectors["t_jup"]
    if not np.allclose(np.diff(times), 5.0):
        raise ValueError("Expected five-day Horizons vectors")
    positions = [s(times) for s in (dyn.sp_sun, dyn.sp_sat, dyn.sp_ura, dyn.sp_nep, dyn.sp_ear)]
    positions.extend(vectors["r_" + k] for k in ("venus", "mars", "mercury"))
    spline = CubicSpline(times, np.stack(positions, axis=1) - vectors["r_bary"][:, None, :])
    return times[0], np.ascontiguousarray(spline.c.transpose(1, 2, 3, 0))


@njit(cache=True)
def acceleration(t, r, start, table, nbody):
    out = np.empty(3)
    _force(t, r, start, table, nbody, out, np.empty(3))
    return out


@njit(cache=True)
def _force(t, r, start, table, nbody, a, d):
    q = max(1e-8, r[0] ** 2 + r[1] ** 2 + r[2] ** 2)
    z = r[0] * POLE[0] + r[1] * POLE[1] + r[2] * POLE[2]
    c = 1.5 * J2R2 / q
    for k in range(3):
        a[k] = -GM_JUP / (q * math.sqrt(q)) * ((1 + c * (1 - 5 * z * z / q)) * r[k] + 2 * c * z * POLE[k])
    i = max(0, min(int((t - start) / 5), len(table) - 1))
    dt = t - start - 5 * i
    for j in range(nbody):
        s2 = b2 = 0.0
        for k in range(3):
            p = table[i, j, k]
            d[k] = ((p[0] * dt + p[1]) * dt + p[2]) * dt + p[3]
            s2 += d[k] ** 2
            b2 += (d[k] - r[k]) ** 2
        for k in range(3):
            a[k] += GM[j] * ((d[k] - r[k]) / (b2 * math.sqrt(b2)) - d[k] / (s2 * math.sqrt(s2)))


@njit(cache=True)
def integrate(epoch, seeds, times, step, start, table, nbody):
    """Positions and velocities at sorted times, starting afresh on each side of epoch."""
    out = np.empty((len(seeds), len(times), 6))
    # Reuse one scratch buffer for the entire batch, not one allocation
    # per force evaluation per trial orbit.
    a, b, c, d, tmp, delta = np.empty((6, 3))
    for s in range(len(seeds)):
        for direction in (-1, 1):
            t = epoch
            r, v = seeds[s, :3].copy(), seeds[s, 3:].copy()
            for j in range(len(times)):
                i = j if direction > 0 else len(times) - j - 1
                target = times[i]
                if (target >= epoch) != (direction > 0):
                    continue
                while direction * (target - t) > 0:
                    h = direction * min(abs(target - t), step)
                    _force(t, r, start, table, nbody, a, delta)
                    for k in range(3):
                        tmp[k] = r[k] + h / 2 * v[k]
                    _force(t + h / 2, tmp, start, table, nbody, b, delta)
                    for k in range(3):
                        tmp[k] += h * h / 4 * a[k]
                    _force(t + h / 2, tmp, start, table, nbody, c, delta)
                    for k in range(3):
                        tmp[k] = r[k] + h * v[k] + h * h / 2 * b[k]
                    _force(t + h, tmp, start, table, nbody, d, delta)
                    for k in range(3):
                        r[k] += h * v[k] + h * h / 6 * (a[k] + b[k] + c[k])
                        v[k] += h / 6 * (a[k] + 2 * b[k] + 2 * c[k] + d[k])
                    t += h
                out[s, i, :3], out[s, i, 3:] = r, v
    return out
