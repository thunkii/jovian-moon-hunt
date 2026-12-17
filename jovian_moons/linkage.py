"""Find a common bound orbit for a proposed group of Jovian tracklets.

A short track determines four coordinates but barely constrains distance
and radial speed. Search those two dimensions before differential correction:
a local covariance at one nominal orbit misses whole revolution-count aliases.
"""

from itertools import combinations

import numpy as np
from scipy.optimize import least_squares

from .dynamics import C_AU_DAY, EPOCH_COMMON_JD, GM_JUP
from .integration import GM, integrate

ARCSEC = 206264.806247
SCALE = np.array([1.0, 1.0, 1.0, 0.01, 0.01, 0.01])


class Linker:
    def __init__(self, dyn, seasons):
        self.dyn = dyn
        p = dyn.prep_obs([o for group in seasons for o in group])
        ends = np.cumsum(list(map(len, seasons)))
        self.groups = np.split(np.arange(ends[-1]), ends[:-1])
        self.los = p["u_vec"]
        ra = p["ra_rad"]
        east = np.column_stack((-np.sin(ra), np.cos(ra), np.zeros_like(ra)))
        self.axes = np.stack((east, np.cross(self.los, east)), axis=2)
        # Nominal emission geometry at Jupiter's distance. Correct for the
        # individual satellite light time using its relative velocity below.
        times = p["t_tdb"]
        self.te = times - 0.025
        for _ in range(3):
            self.center = dyn.sp_jup(self.te) - p["r_obs"]
            self.dist = np.linalg.norm(self.center, axis=1)
            self.te = times - self.dist / C_AU_DAY
        self.velocity = dyn.sp_vjup(self.te)

    def residual(self, epoch, states, ix, step, nbody):
        tracks = integrate(epoch, np.atleast_2d(states), self.te[ix], step, *self.dyn.tides, nbody)
        vec = tracks[..., :3] + self.center[ix]
        dt = (self.dist[ix] - np.linalg.norm(vec, axis=-1)) / C_AU_DAY
        vec += (tracks[..., 3:] + self.velocity[ix]) * dt[..., None]
        # Project onto the observed tangent plane (no RA wrap at 0h).
        along = np.einsum("sij,ij->si", vec, self.los[ix])
        sky = np.einsum("sij,ijk->sik", vec, self.axes[ix])
        return -ARCSEC * sky / along[..., None]

    def pairs(self):
        """Prefer nearby oppositions with a measured rate on both sides."""
        spans = [np.ptp(self.te[g]) for g in self.groups]
        ranked = []
        for a, b in combinations(range(len(spans)), 2):
            gap = self.te[self.groups[b][0]] - self.te[self.groups[a][-1]]
            # The short-track expansion below is not valid over half an orbit.
            if spans[b] <= 60 and (spans[b] >= spans[a] or spans[a] > 60):
                a, b = b, a
            if not 0 < spans[a] <= 60:
                continue
            cost = gap / min(1.0, spans[a]) / min(1.0, max(0.1, spans[b]))
            ranked.append((cost, a, b))
        for _, a, b in sorted(ranked)[:3]:
            yield self.groups[a], self.groups[b]

    def seeds(self, ix, target):
        """Grid of bound initial states, ranked by the second track's endpoints."""
        # Only the initial grid allocates (trial orbits × visits × 3).
        # Use a bounded time sample there, then fit every measurement.
        if len(ix) > 32:
            ix = ix[np.linspace(0, len(ix) - 1, 32, dtype=int)]
        epoch = 0.5 * (self.te[ix[0]] + self.te[ix[-1]])
        t = self.te[ix] - epoch
        z, vz = np.meshgrid(np.linspace(-0.21, 0.21, 121), np.linspace(-0.0024, 0.0024, 121))
        z, vz = z.ravel(), vz.ravel()
        line = np.linalg.pinv(np.column_stack((np.ones_like(t), t)))
        los = self.los[ix]
        axis = los.mean(axis=0)
        axis /= np.linalg.norm(axis)
        base = self.dist[ix, None] * los - self.center[ix]
        r0, v0 = line @ base
        r = r0 + z[:, None] * axis
        v = v0 + vz[:, None] * axis + z[:, None] * (line[1] @ los)
        if np.ptp(t) > 4:
            # Remove sky-plane curvature while keeping each trial's line-of-sight
            # coordinates fixed. Acceleration and jerk suffice for seeding only.
            dt = t[None, :, None]
            for _ in range(3):
                radius = np.linalg.norm(r, axis=1)[:, None]
                acc = -GM_JUP * r / radius**3
                jerk = -GM_JUP * (v - 3 * r * np.sum(r * v, axis=1)[:, None] / radius**2) / radius**3
                est = r[:, None] + dt * v[:, None] + dt**2 / 2 * acc[:, None] + dt**3 / 6 * jerk[:, None]
                depth = np.sum((est - base) * los, axis=2)
                err = base + depth[..., None] * (los + (v[:, None] + self.velocity[ix]) / C_AU_DAY) - est
                corr = np.einsum("ji,kil->kjl", line, err)
                corr -= (corr @ axis)[..., None] * axis
                r += corr[:, 0]
                v += corr[:, 1]

        inv_a = 2 / np.linalg.norm(r, axis=1) - np.sum(v * v, axis=1) / GM_JUP
        ecc2 = 1 - np.sum(np.cross(r, v) ** 2, axis=1) * inv_a / GM_JUP
        keep = (inv_a > 1 / 0.24) & (inv_a < 1 / 0.05) & (ecc2 < 0.68**2)
        states = np.column_stack((r, v))[keep]
        offsets = np.column_stack((z, 75 * vz))[keep]
        residuals = self.residual(epoch, states, target[[0, -1]], 3.5, 2)
        visited = []
        for i in np.argsort(np.linalg.norm(residuals, axis=(1, 2))):
            # Do not spend the entire refinement budget in one grid valley.
            if any(np.linalg.norm(offsets[i] - q) < 0.012 for q in visited):
                continue
            visited.append(offsets[i])
            yield epoch, states[i]
            if len(visited) == 45:
                break

    def correct(self, epoch, seed, ix, step, nbody, evaluations):
        def fun(p):
            return self.residual(epoch, p * SCALE, ix, step, nbody).ravel()

        sol = least_squares(
            fun, seed / SCALE, method="lm", x_scale="jac", max_nfev=evaluations, ftol=1e-10, xtol=1e-12
        )
        state = sol.x * SCALE
        rms = np.sqrt(2 * np.mean(sol.fun**2))
        return state, float(rms), sol

    def fit(self):
        # Reject backwards lines of sight and points beyond Jupiter's Hill
        # sphere before a tangent-plane projection can alias them onto the arc.
        if np.any(np.linalg.norm(self.center - self.dist[:, None] * self.los, axis=1) > 0.4):
            return None
        best = None
        for first, second in self.pairs():
            pair = np.sort(np.r_[first, second])
            for epoch, seed in self.seeds(first, second):
                state, rms, _ = self.correct(epoch, seed, pair, 2.0, 2, 45)
                if rms > 2 or not self.dyn.state_to_elements(state[:3], state[3:])["bound"]:
                    continue
                # Refit *all* submitted positions, not just the successful pair.
                state, rms, _ = self.correct(epoch, state, slice(None), 1.5, 2, 80)
                if rms > 3 or not self.dyn.state_to_elements(state[:3], state[3:])["bound"]:
                    continue
                result = self.finish(epoch, state)
                if result is not None and (best is None or result["rms_2d"] < best["rms_2d"]):
                    best = result
                    if best["rms_2d"] <= 0.5 and best["max_res"] <= 1.0:
                        return best
        return best

    def finish(self, epoch, state):
        """Refine the common-epoch state using all perturbers and no clipping."""
        t0 = EPOCH_COMMON_JD
        seed = integrate(epoch, state[None], np.array([t0]), 0.25, *self.dyn.tides, len(GM))[0, 0]
        y, rms, sol = self.correct(t0, seed, slice(None), 0.25, len(GM), 40)
        el = self.dyn.state_to_elements(y[:3], y[3:])
        peak = float(np.max(np.linalg.norm(sol.fun.reshape(-1, 2), axis=1)))
        if not sol.success or not el["bound"] or not (rms <= 1.0 and peak <= 3.0):
            return None
        jac = sol.jac / SCALE
        if np.linalg.matrix_rank(jac) < 6:
            return None
        inv = np.linalg.pinv(jac)
        cov = inv @ inv.T
        return dict(
            t0_jd=t0,
            y_fit=y,
            elements=el,
            res_arcsec=sol.fun,
            cov=cov,
            rms_2d=rms,
            rms_1d=rms / np.sqrt(2.0),
            max_res=peak,
        )
