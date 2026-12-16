"""Full N-body Jovicentric orbit propagator and multi-opposition differential corrector (2001–2026).

Integrates Jovicentric equations of motion with 8th-order Dormand–Prince (DOP853) under
point-mass gravity from Jupiter, the Sun (+ inner planets), Saturn, Uranus, and Neptune,
with light-time iteration, exact UTC -> TDB time conversion, and topocentric MPC observatory
parallax. Supports single-opposition RK4 grid screening, multi-year Line-of-Variation (LOV)
opposition bridging, and dense (z, vz) 2D tracklet-to-opposition linking.
"""
import json
import math
from pathlib import Path
import numpy as np
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from .config import EPHEMERIS_DIR, ORBITS_DIR
from .mpc import split_oppositions

AU_KM = 149597870.7
DAY_S = 86400.0
KM3S2_TO_AU3D2 = (DAY_S**2) / (AU_KM**3)
R_EARTH_AU = 6378.137 / AU_KM
C_AU_DAY = 299792.458 * DAY_S / AU_KM

GM_SUN = 1.32712440041279419e11 * KM3S2_TO_AU3D2
GM_INNER = (22031.87 + 324858.59 + 403503.24 + 42828.38) * KM3S2_TO_AU3D2
GM_JUP = 126712764.100000 * KM3S2_TO_AU3D2
GM_SAT = 37940584.841800 * KM3S2_TO_AU3D2
GM_URA = 5794556.400000 * KM3S2_TO_AU3D2
GM_NEP = 6836527.100580 * KM3S2_TO_AU3D2

# J2000 obliquity (IAU 1976)
EPS_J2000 = np.deg2rad(84381.448 / 3600.0)
ROT_EQ_TO_ECL = np.array([
    [1.0, 0.0, 0.0],
    [0.0, np.cos(EPS_J2000), np.sin(EPS_J2000)],
    [0.0, -np.sin(EPS_J2000), np.cos(EPS_J2000)],
])

EPOCH_COMMON_JD = 2460676.5  # 2025-01-01 00:00:00 TDB


def classify_group(a_mkm, e, i_deg, name=""):
    """Classify a Jovian moon into its standard dynamical family."""
    if a_mkm < 2.5:
        return "Galilean" if name in ("Io", "Europa", "Ganymede", "Callisto") else "Inner"
    if i_deg < 90.0:
        if 10.5 <= a_mkm <= 13.5 and 22.0 <= i_deg <= 34.0:
            return "Himalia"
        return "Other Prograde"
    if i_deg >= 160.0 and 21.5 <= a_mkm <= 25.8 and e < 0.42:
        return "Carme"
    if 142.0 <= i_deg <= 159.5 and 18.0 <= a_mkm <= 22.5 and e < 0.42:
        return "Ananke"
    if i_deg >= 159.5:
        return "Carme"
    return "Pasiphae"


class JupDynamics:
    """25-year (2001–2026) N-body Jovicentric propagator and orbit determination engine."""

    def __init__(self, vec_npz=None, obscodes_json=None):
        vec_path = Path(vec_npz) if vec_npz else (EPHEMERIS_DIR / "vec0126_ssb.npz")
        obs_path = Path(obscodes_json) if obscodes_json else (ORBITS_DIR / "mpc_obscodes.json")
        d = np.load(vec_path)
        self.sp_sun = CubicSpline(d["t_sun"], d["r_sun"])
        self.sp_jup = CubicSpline(d["t_jup"], d["r_jup"])
        self.sp_vjup = CubicSpline(d["t_jup"], d["v_jup"])
        self.sp_sat = CubicSpline(d["t_sat"], d["r_sat"])
        self.sp_ura = CubicSpline(d["t_ura"], d["r_ura"])
        self.sp_nep = CubicSpline(d["t_nep"], d["r_nep"])
        self.sp_ear = CubicSpline(d["t_earth"], d["r_earth"])
        with open(obs_path, "r", encoding="utf-8") as f:
            self.obscodes = json.load(f)

    def obs_ssb_pos(self, mjd_utc, stn="568"):
        """Return (r_obs_ssb_au_j2000, jd_tdb) for an MPC observatory at UTC MJD."""
        t_ast = Time(mjd_utc, format="mjd", scale="utc")
        jd_utc = mjd_utc + 2400000.5
        jd_tdb = float(t_ast.tdb.jd)
        sc = self.obscodes.get(stn, self.obscodes.get("568", {"lon_deg": 204.5278, "rcos": 0.94101, "rsin": 0.33754}))
        lon = np.deg2rad(sc["lon_deg"])
        rcos, rsin = sc["rcos"], sc["rsin"]
        d_ut = jd_utc - 2451545.0
        era = 2.0 * np.pi * (0.7790572732640 + 1.00273781191135448 * d_ut)
        T = d_ut / 36525.0
        zeta = np.deg2rad((2306.2181 * T) / 3600.0)
        z = zeta
        theta = np.deg2rad((2004.3109 * T) / 3600.0)
        lst = era + lon
        r_tod = R_EARTH_AU * np.array([rcos * np.cos(lst), rcos * np.sin(lst), rsin])
        cz, sz = np.cos(z), np.sin(z)
        ct, st = np.cos(theta), np.sin(theta)
        cze, sze = np.cos(zeta), np.sin(zeta)
        r_j2k = (
            np.array([[cze, -sze, 0], [sze, cze, 0], [0, 0, 1]])
            @ (np.array([[ct, 0, -st], [0, 1, 0], [st, 0, ct]])
            @ (np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]) @ r_tod))
        )
        return self.sp_ear(jd_tdb) + r_j2k, jd_tdb

    def accel(self, t, rho):
        """Jovicentric N-body acceleration (AU/day^2) at JD_TDB t."""
        r2 = rho[0] * rho[0] + rho[1] * rho[1] + rho[2] * rho[2]
        r = math.sqrt(r2)
        if r < 1e-4:
            r = 1e-4
            r2 = r * r
        a = -GM_JUP * rho / (r2 * r)
        rj = self.sp_jup(t)
        for gm, sp in (
            (GM_SUN + GM_INNER, self.sp_sun),
            (GM_SAT, self.sp_sat),
            (GM_URA, self.sp_ura),
            (GM_NEP, self.sp_nep),
        ):
            d_kj = sp(t) - rj
            d_ks = d_kj - rho
            a = a + gm * (d_ks / (np.dot(d_ks, d_ks) ** 1.5) - d_kj / (np.dot(d_kj, d_kj) ** 1.5))
        return a

    def propagate(self, t0, y0, t_min, t_max, rtol=1e-10, atol=1e-12):
        """Integrate state y0=[rx,ry,rz,vx,vy,vz] from t0 across [t_min, t_max]; return callable ev(t)."""
        def rhs(t, y):
            return np.concatenate([y[3:], self.accel(t, y[:3])])

        sol_b = (
            solve_ivp(rhs, (t0, t_min - 1.0), y0, method="DOP853", dense_output=True, rtol=rtol, atol=atol)
            if (t_min - 0.5) < t0
            else None
        )
        sol_f = (
            solve_ivp(rhs, (t0, t_max + 1.0), y0, method="DOP853", dense_output=True, rtol=rtol, atol=atol)
            if (t_max + 0.5) > t0
            else None
        )

        def ev(t):
            if t < t0:
                return sol_b.sol(t)
            if t > t0:
                return sol_f.sol(t)
            return y0

        return ev

    def propagate_to_times(self, t0, y0, t_targets, rtol=1e-10, atol=1e-12):
        ev = self.propagate(t0, y0, min(min(t_targets), t0), max(max(t_targets), t0), rtol=rtol, atol=atol)
        return {tt: ev(tt) for tt in t_targets}

    def predict_radec(self, ev, mjd_utc, stn="568"):
        """Compute light-time-corrected astrometric (RA_deg, Dec_deg, delta_au) at UTC MJD."""
        r_obs, jd_tdb = self.obs_ssb_pos(mjd_utc, stn)
        tau = 0.025
        for _ in range(3):
            t_em = jd_tdb - tau
            dvec = (self.sp_jup(t_em) + ev(t_em)[:3]) - r_obs
            dist = float(np.linalg.norm(dvec))
            tau = dist / C_AU_DAY
        ra = math.degrees(math.atan2(dvec[1], dvec[0]) % (2.0 * np.pi))
        dec = math.degrees(math.asin(max(-1.0, min(1.0, dvec[2] / dist))))
        return ra, dec, dist

    def state_to_elements(self, r_eq, v_eq):
        """Convert ICRF equatorial Jovicentric (r_au, v_au_d) to J2000 ecliptic osculating elements."""
        r = ROT_EQ_TO_ECL @ r_eq
        v = ROT_EQ_TO_ECL @ v_eq
        rmag = float(np.linalg.norm(r))
        vmag = float(np.linalg.norm(v))
        h = np.cross(r, v)
        hmag = float(np.linalg.norm(h))
        n = np.cross(np.array([0.0, 0.0, 1.0]), h)
        nmag = float(np.linalg.norm(n))
        e_vec = ((vmag**2 - GM_JUP / rmag) * r - np.dot(r, v) * v) / GM_JUP
        e = float(np.linalg.norm(e_vec))
        eps = 0.5 * vmag**2 - GM_JUP / rmag
        a = float(-GM_JUP / (2.0 * eps)) if abs(eps) > 1e-18 else float("inf")
        inc = float(np.rad2deg(np.arccos(np.clip(h[2] / max(hmag, 1e-18), -1.0, 1.0))))
        om = float(np.rad2deg(np.arccos(np.clip(n[0] / max(nmag, 1e-18), -1.0, 1.0))))
        if n[1] < 0:
            om = 360.0 - om
        w = float(np.rad2deg(np.arccos(np.clip(np.dot(n, e_vec) / max(nmag * e, 1e-18), -1.0, 1.0))))
        if e_vec[2] < 0:
            w = 360.0 - w
        nu = float(np.rad2deg(np.arccos(np.clip(np.dot(e_vec, r) / max(e * rmag, 1e-18), -1.0, 1.0))))
        if np.dot(r, v) < 0:
            nu = 360.0 - nu
        if a > 0 and e < 1.0:
            E = 2.0 * np.arctan2(
                np.sqrt(1.0 - e) * np.sin(np.deg2rad(nu) / 2.0),
                np.sqrt(1.0 + e) * np.cos(np.deg2rad(nu) / 2.0),
            )
            M = float(np.rad2deg((E - e * np.sin(E)) % (2.0 * np.pi)))
            P = float(2.0 * np.pi * np.sqrt(a**3 / GM_JUP))
        else:
            M, P = 0.0, float("nan")
        a_mkm = a * AU_KM / 1e6
        return {
            "a_mkm": float(a_mkm),
            "e": e,
            "i_deg": inc,
            "om_deg": om % 360.0,
            "w_deg": w % 360.0,
            "M_deg": M % 360.0,
            "q_mkm": float(a_mkm * (1.0 - e)),
            "Q_mkm": float(a_mkm * (1.0 + e)),
            "P_days": P,
            "bound": bool(eps < 0 and 0.01 < a < 0.36 and e < 0.85),
        }

    def prep_obs(self, obs_list):
        """Precompute topocentric observer positions, TDB times, and unit line-of-sight vectors."""
        obs_list = sorted(obs_list, key=lambda o: o["mjd"])
        r_obs, t_tdb, ra_rad, dec_rad, u_vec = [], [], [], [], []
        for o in obs_list:
            ro, jt = self.obs_ssb_pos(o["mjd"], o.get("stn", "568"))
            ra, dec = np.deg2rad(o["ra"]), np.deg2rad(o["dec"])
            r_obs.append(ro)
            t_tdb.append(jt)
            ra_rad.append(ra)
            dec_rad.append(dec)
            u_vec.append(np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]))
        return {
            "obs": obs_list,
            "r_obs": np.array(r_obs),
            "t_tdb": np.array(t_tdb),
            "ra_rad": np.array(ra_rad),
            "dec_rad": np.array(dec_rad),
            "u_vec": np.array(u_vec),
        }

    def eval_residuals(self, prep, t0_jd, y, rtol=1e-9, atol=1e-11):
        """Return interleaved [dRA*cosDec, dDec, ...] residuals in arcseconds."""
        t_tdb, r_obs, ra_rad, dec_rad = prep["t_tdb"], prep["r_obs"], prep["ra_rad"], prep["dec_rad"]
        n = len(t_tdb)
        ev = self.propagate(t0_jd, y, t_tdb[0], t_tdb[-1], rtol=rtol, atol=atol)
        out = np.empty(2 * n)
        for i in range(n):
            tau = 0.025
            for _ in range(2):
                t_em = t_tdb[i] - tau
                dvec = (self.sp_jup(t_em) + ev(t_em)[:3]) - r_obs[i]
                dist = float(np.linalg.norm(dvec))
                tau = dist / C_AU_DAY
            ra_c = math.atan2(dvec[1], dvec[0]) % (2.0 * np.pi)
            dec_c = math.asin(max(-1.0, min(1.0, dvec[2] / dist)))
            dra = ((ra_rad[i] - ra_c + np.pi) % (2.0 * np.pi) - np.pi) * math.cos(dec_rad[i])
            ddec = dec_rad[i] - dec_c
            out[2 * i] = dra * 206264.806247
            out[2 * i + 1] = ddec * 206264.806247
        return out

    def lm_fit(self, prep, t0_jd, y_seed, max_nfev=60, rtol=1e-10, atol=1e-12):
        """Levenberg–Marquardt differential correction around state y_seed at epoch t0_jd."""
        scale = np.array([1e-3, 1e-3, 1e-3, 1e-5, 1e-5, 1e-5])

        def res_fn(p):
            y = y_seed + p * scale
            try:
                return self.eval_residuals(prep, t0_jd, y, rtol=rtol, atol=atol)
            except Exception:
                return np.full(2 * len(prep["t_tdb"]), 1e6)

        sol = least_squares(res_fn, np.zeros(6), method="lm", max_nfev=max_nfev)
        y_fit = y_seed + sol.x * scale
        res = self.eval_residuals(prep, t0_jd, y_fit, rtol=1e-10, atol=1e-12)
        dra, ddec = res[0::2], res[1::2]
        rms_2d = float(np.sqrt(np.mean(dra**2 + ddec**2)))
        cov = None
        try:
            J = sol.jac / scale[None, :]
            cov = np.linalg.inv(J.T @ J + 1e-18 * np.eye(6))
        except Exception:
            pass
        return {
            "t0_jd": float(t0_jd),
            "y_fit": y_fit,
            "res_arcsec": res,
            "rms_2d": rms_2d,
            "rms_1d": rms_2d / math.sqrt(2.0),
            "max_res": float(np.max(np.hypot(dra, ddec))),
            "elements": self.state_to_elements(y_fit[:3], y_fit[3:]),
            "cov": cov,
        }

    def _fast_rk4(self, t0, y0, t_targets):
        y = y0.copy()
        t = t0
        out = {}
        for tt in sorted(t_targets):
            dt_tot = tt - t
            n_steps = max(2, int(abs(dt_tot) / 6.0) + 1)
            h = dt_tot / n_steps
            for _ in range(n_steps):
                r1, v1 = y[:3], y[3:]
                a1 = self.accel(t, r1)
                r2, v2 = r1 + 0.5 * h * v1, v1 + 0.5 * h * a1
                a2 = self.accel(t + 0.5 * h, r2)
                r3, v3 = r1 + 0.5 * h * v2, v1 + 0.5 * h * a2
                a3 = self.accel(t + 0.5 * h, r3)
                r4, v4 = r1 + h * v3, v1 + h * a3
                a4 = self.accel(t + h, r4)
                y = np.concatenate([
                    r1 + (h / 6.0) * (v1 + 2 * v2 + 2 * v3 + v4),
                    v1 + (h / 6.0) * (a1 + 2 * a2 + 2 * a3 + a4),
                ])
                t += h
            out[tt] = y.copy()
        return out

    def fit_single_opp(self, obs_list, return_all=False, max_e_prefer=0.60):
        """Fit a single-opposition arc via fast RK4 (z0, z1) grid search + LM polish."""
        prep = self.prep_obs(obs_list)
        t_tdb, r_obs, u_vec = prep["t_tdb"], prep["r_obs"], prep["u_vec"]
        ra_rad, dec_rad = prep["ra_rad"], prep["dec_rad"]
        n = len(t_tdb)
        t0_jd = float(np.median(t_tdb))
        idx1 = n - 1
        rj0, rj1 = self.sp_jup(t_tdb[0]), self.sp_jup(t_tdb[idx1])
        d0_nom = float(np.linalg.norm(rj0 - r_obs[0]))
        d1_nom = float(np.linalg.norm(rj1 - r_obs[idx1]))
        dt_init = t_tdb[idx1] - t_tdb[0]

        best_prog = (1e18, None)
        best_rf = (1e18, None)
        best_rb = (1e18, None)
        zs = np.linspace(-0.24, 0.24, 15)
        check_idxs = list(range(n)) if n <= 10 else sorted(set([0, 1, n // 3, n // 2, 2 * n // 3, n - 2, n - 1]))
        t_em_check = [t_tdb[idx] - d0_nom / C_AU_DAY for idx in check_idxs]
        t_end_em = t_tdb[idx1] - d1_nom / C_AU_DAY
        t_targets = sorted(set(t_em_check + [t0_jd]))
        t_start_em = t_tdb[0] - d0_nom / C_AU_DAY
        rj_em = {tt: self.sp_jup(tt) for tt in t_em_check}
        n_picard = 2 if dt_init > 35.0 else 1

        for z0 in zs:
            rho0 = (r_obs[0] + (d0_nom + z0) * u_vec[0]) - rj0
            r0_n = float(np.linalg.norm(rho0))
            if not (0.015 < r0_n < 0.36):
                continue
            dz_max = min(0.24, max(0.004, 0.0024 * dt_init))
            for z1 in np.linspace(max(-0.24, z0 - dz_max), min(0.24, z0 + dz_max), 15):
                rho1 = (r_obs[idx1] + (d1_nom + z1) * u_vec[idx1]) - rj1
                r1_n = float(np.linalg.norm(rho1))
                if not (0.015 < r1_n < 0.36):
                    continue
                a0_g = self.accel(t_tdb[0], rho0)
                a1_g = self.accel(t_tdb[idx1], rho1)
                v0 = (rho1 - rho0) / dt_init - 0.5 * (0.5 * (a0_g + a1_g)) * dt_init
                if 0.5 * np.dot(v0, v0) - GM_JUP / r0_n >= 0.15 * GM_JUP / r0_n:
                    continue
                try:
                    for _ in range(n_picard):
                        st1 = self._fast_rk4(t_start_em, np.concatenate([rho0, v0]), [t_end_em])
                        v0 = v0 + (rho1 - st1[t_end_em][:3]) / dt_init
                    if 0.5 * np.dot(v0, v0) - GM_JUP / r0_n >= 0:
                        continue
                    states = self._fast_rk4(t_start_em, np.concatenate([rho0, v0]), t_targets)
                    err2 = 0.0
                    for idx, tt in zip(check_idxs, t_em_check):
                        dvec = (rj_em[tt] + states[tt][:3]) - r_obs[idx]
                        dist = float(np.linalg.norm(dvec))
                        ra_c = math.atan2(dvec[1], dvec[0]) % (2 * np.pi)
                        dec_c = math.asin(max(-1.0, min(1.0, dvec[2] / dist)))
                        dra = ((ra_rad[idx] - ra_c + np.pi) % (2 * np.pi) - np.pi) * math.cos(dec_rad[idx])
                        ddec = dec_rad[idx] - dec_c
                        err2 += dra**2 + ddec**2
                    h_eq = np.cross(rho0, v0)
                    hz_ecl = -h_eq[1] * np.sin(EPS_J2000) + h_eq[2] * np.cos(EPS_J2000)
                    if hz_ecl >= 0:
                        if err2 < best_prog[0]:
                            best_prog = (err2, states[t0_jd])
                    elif z0 >= 0:
                        if err2 < best_rf[0]:
                            best_rf = (err2, states[t0_jd])
                    else:
                        if err2 < best_rb[0]:
                            best_rb = (err2, states[t0_jd])
                except Exception:
                    continue

        seeds = [s[1] for s in sorted([best_prog, best_rf, best_rb], key=lambda x: x[0]) if s[1] is not None]
        results = []
        for ys in seeds:
            try:
                res = self.lm_fit(prep, t0_jd, ys, max_nfev=55)
                if res["elements"]["bound"]:
                    dup = False
                    for r0 in results:
                        if np.linalg.norm(res["y_fit"][:3] - r0["y_fit"][:3]) < 5e-3:
                            if res["rms_2d"] < r0["rms_2d"]:
                                r0.update(res)
                            dup = True
                            break
                    if not dup:
                        results.append(res)
            except Exception:
                pass
        # Sort favoring physically plausible moderate eccentricity (e < max_e_prefer) when RMS is comparable
        results.sort(key=lambda r: (0 if r["elements"]["e"] < max_e_prefer else 1, r["rms_2d"]))
        if return_all:
            return results
        return results[0] if results else None

    def bridge_lov(self, seed_fit, target_obs, base_obs, n_lov=61, sigma_max=10.0):
        """Sample along the covariance Line of Variation (LOV) to bridge a 1–6 year gap."""
        t0, y0, cov = seed_fit["t0_jd"], seed_fit["y_fit"], seed_fit["cov"]
        prep_target = self.prep_obs([target_obs[0]])
        prep_comb = self.prep_obs(base_obs + target_obs)
        if cov is not None:
            eigvals, eigvecs = np.linalg.eigh(cov)
            idx = np.argsort(eigvals)[::-1]
            v1 = eigvecs[:, idx[0]]
            s1 = math.sqrt(max(eigvals[idx[0]], 1e-12))
        else:
            v1 = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
            s1 = 0.02
        step_unit = v1 * max(s1, 0.015 / max(float(np.linalg.norm(v1[:3])), 1e-6))

        scored = []
        for k in np.linspace(-sigma_max, sigma_max, n_lov):
            y_try = y0 + k * step_unit
            if not self.state_to_elements(y_try[:3], y_try[3:])["bound"]:
                continue
            try:
                res = self.eval_residuals(prep_target, t0, y_try, rtol=1e-7, atol=1e-9)
                scored.append((float(np.hypot(res[0], res[1])), y_try))
            except Exception:
                continue
        scored.sort(key=lambda x: x[0])

        best = None
        for _, y_try in scored[:6]:
            try:
                fit = self.lm_fit(prep_comb, t0, y_try, max_nfev=60, rtol=1e-9, atol=1e-11)
                if fit["elements"]["bound"] and (best is None or fit["rms_2d"] < best["rms_2d"]):
                    best = fit
                if best is not None and best["rms_2d"] < 1.0:
                    break
            except Exception:
                continue
        return best

    def fit_multi_opp(self, obs_list):
        """Automatically fit either a single-opposition or multi-year (up to 25 yr) arc."""
        opps = split_oppositions(obs_list)
        if len(opps) == 1:
            return self.fit_single_opp(obs_list, return_all=False)

        idx_seed = int(np.argmax([g[-1]["mjd"] - g[0]["mjd"] for g in opps]))
        seed_fits = self.fit_single_opp(opps[idx_seed], return_all=True)
        if not seed_fits:
            return None

        rem_init = [i for i in range(len(opps)) if i != idx_seed]

        def next_closest(used, rem):
            t_lo = min(opps[i][0]["mjd"] for i in used)
            t_hi = max(opps[i][-1]["mjd"] for i in used)
            def dist(i):
                ti = 0.5 * (opps[i][0]["mjd"] + opps[i][-1]["mjd"])
                return (t_lo - ti) if ti < t_lo else ((ti - t_hi) if ti > t_hi else 0.0)
            return min(rem, key=dist)

        best_full = None
        for sfit in seed_fits:
            cur_fit = sfit
            cur_used, cur_rem = [idx_seed], list(rem_init)
            ok = True
            while cur_rem:
                nxt = next_closest(cur_used, cur_rem)
                base_obs = [o for i in cur_used for o in opps[i]]
                target_obs = opps[nxt]
                prep_comb = self.prep_obs(base_obs + target_obs)
                try:
                    direct = self.lm_fit(prep_comb, cur_fit["t0_jd"], cur_fit["y_fit"], max_nfev=55, rtol=1e-9, atol=1e-11)
                except Exception:
                    direct = None
                if direct is not None and direct["elements"]["bound"] and direct["rms_2d"] < 1.5:
                    cur_fit = direct
                else:
                    bridged = self.bridge_lov(cur_fit, target_obs, base_obs, n_lov=61, sigma_max=10.0)
                    if bridged is None or bridged["rms_2d"] > 3.0:
                        bridged = self.bridge_lov(cur_fit, target_obs, base_obs, n_lov=121, sigma_max=20.0)
                    if bridged is None or bridged["rms_2d"] > 5.0:
                        ok = False
                        break
                    cur_fit = bridged
                cur_used.append(nxt)
                cur_rem.remove(nxt)
            if ok:
                cur_fit = self.lm_fit(self.prep_obs(obs_list), cur_fit["t0_jd"], cur_fit["y_fit"], max_nfev=60)
                if best_full is None or cur_fit["rms_2d"] < best_full["rms_2d"]:
                    best_full = cur_fit
                if best_full["rms_2d"] < 0.6:
                    break
        return best_full
