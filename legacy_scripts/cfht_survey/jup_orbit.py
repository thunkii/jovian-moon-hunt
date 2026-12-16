import os, math
import numpy as np
from datetime import datetime, timedelta
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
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

# Mauna Kea (CFHT, MPC 568): lon=204.5278 deg, rho*cos(phi')=0.94101, rho*sin(phi')=+0.33754
SITE_568 = (np.deg2rad(204.5278), 0.94101, 0.33754)

# J2000 obliquity (IAU 1976)
EPS_J2000 = np.deg2rad(84381.448 / 3600.0)
ROT_EQ_TO_ECL = np.array([
    [1.0, 0.0, 0.0],
    [0.0, np.cos(EPS_J2000), np.sin(EPS_J2000)],
    [0.0, -np.sin(EPS_J2000), np.cos(EPS_J2000)],
])

def _load_vec(fname):
    t, r, v = [], [], []
    in_soe = False
    with open(f"{PROJ}/{fname}") as f:
        for line in f:
            if "$$SOE" in line: in_soe = True; continue
            if "$$EOE" in line: break
            if not in_soe: continue
            p = line.split(",")
            if len(p) < 8: continue
            t.append(float(p[0]))
            r.append([float(p[2]), float(p[3]), float(p[4])])
            v.append([float(p[5]), float(p[6]), float(p[7])])
    return np.array(t), np.array(r), np.array(v)

class JupDynamics:
    def __init__(self):
        ts, rs, _ = _load_vec("vec2003_sun.txt")
        tj, rj, vj = _load_vec("vec2003_jup.txt")
        tsa, rsa, _ = _load_vec("vec2003_sat.txt")
        tu, ru, _ = _load_vec("vec2003_ura.txt")
        tn, rn, _ = _load_vec("vec2003_nep.txt")
        te, re, _ = _load_vec("vec2003_earth.txt")
        self.sp_sun = CubicSpline(ts, rs)
        self.sp_jup = CubicSpline(tj, rj)
        self.sp_vjup = CubicSpline(tj, vj)
        self.sp_sat = CubicSpline(tsa, rsa)
        self.sp_ura = CubicSpline(tu, ru)
        self.sp_nep = CubicSpline(tn, rn)
        self.sp_ear = CubicSpline(te, re)

    def mjd_utc_to_jd_tdb(self, mjd_utc):
        # In 2003, TAI - UTC = 32 s, TT - TAI = 32.184 s -> TT - UTC = 64.184 s
        jd_tt = mjd_utc + 2400000.5 + 64.184 / 86400.0
        g = np.deg2rad(357.53 + 0.98560028 * (jd_tt - 2451545.0))
        return jd_tt + (0.001657 * np.sin(g)) / 86400.0

    def obs_ssb_pos(self, mjd_utc):
        jd_utc = mjd_utc + 2400000.5
        jd_tdb = self.mjd_utc_to_jd_tdb(mjd_utc)
        lon, rcos, rsin = SITE_568
        d_ut = jd_utc - 2451545.0
        era = 2.0 * np.pi * (0.7790572732640 + 1.00273781191135448 * d_ut)
        T = d_ut / 36525.0
        zeta = np.deg2rad((2306.2181*T) / 3600.0)
        z = np.deg2rad((2306.2181*T) / 3600.0)
        theta = np.deg2rad((2004.3109*T) / 3600.0)
        lst = era + lon
        r_tod = R_EARTH_AU * np.array([rcos * np.cos(lst), rcos * np.sin(lst), rsin])
        cz, sz = np.cos(z), np.sin(z)
        ct, st = np.cos(theta), np.sin(theta)
        cze, sze = np.cos(zeta), np.sin(zeta)
        r_j2k = np.array([[cze,-sze,0],[sze,cze,0],[0,0,1]]) @ (np.array([[ct,0,-st],[0,1,0],[st,0,ct]]) @ (np.array([[cz,-sz,0],[sz,cz,0],[0,0,1]]) @ r_tod))
        return self.sp_ear(jd_tdb) + r_j2k, jd_tdb

    def accel(self, t, rho):
        r2 = rho[0]*rho[0] + rho[1]*rho[1] + rho[2]*rho[2]
        r = np.sqrt(r2)
        if r < 1e-4:
            r = 1e-4; r2 = r*r
        a = -GM_JUP * rho / (r2 * r)
        rj = self.sp_jup(t)
        for gm, sp in ((GM_SUN + GM_INNER, self.sp_sun), (GM_SAT, self.sp_sat), (GM_URA, self.sp_ura), (GM_NEP, self.sp_nep)):
            d_kj = sp(t) - rj
            d_ks = d_kj - rho
            a += gm * (d_ks / (np.dot(d_ks, d_ks)**1.5) - d_kj / (np.dot(d_kj, d_kj)**1.5))
        return a

    def propagate(self, t0, y0, t_min, t_max, rtol=1e-10, atol=1e-12):
        def rhs(t, y):
            return np.concatenate([y[3:], self.accel(t, y[:3])])
        sol_b = solve_ivp(rhs, (t0, t_min - 1.0), y0, method="DOP853", dense_output=True, rtol=rtol, atol=atol) if (t_min - 0.5) < t0 else None
        sol_f = solve_ivp(rhs, (t0, t_max + 1.0), y0, method="DOP853", dense_output=True, rtol=rtol, atol=atol) if (t_max + 0.5) > t0 else None
        def ev(t):
            if t < t0: return sol_b.sol(t)
            if t > t0: return sol_f.sol(t)
            return y0
        return ev

    def predict_radec(self, eval_fn, mjd_utc):
        r_obs, jd_tdb = self.obs_ssb_pos(mjd_utc)
        tau = 0.025
        for _ in range(3):
            t_em = jd_tdb - tau
            r_sat = self.sp_jup(t_em) + eval_fn(t_em)[:3]
            dvec = r_sat - r_obs
            dist = np.linalg.norm(dvec)
            tau = dist / C_AU_DAY
        ra = np.rad2deg(np.arctan2(dvec[1], dvec[0]) % (2.0 * np.pi))
        dec = np.rad2deg(np.arcsin(np.clip(dvec[2] / dist, -1.0, 1.0)))
        return ra, dec, dist

    def state_to_jovicentric_elements(self, r_eq, v_eq):
        r = ROT_EQ_TO_ECL @ r_eq
        v = ROT_EQ_TO_ECL @ v_eq
        rmag = np.linalg.norm(r); vmag = np.linalg.norm(v)
        h = np.cross(r, v); hmag = np.linalg.norm(h)
        n = np.cross(np.array([0.0, 0.0, 1.0]), h); nmag = np.linalg.norm(n)
        e_vec = ((vmag**2 - GM_JUP / rmag) * r - np.dot(r, v) * v) / GM_JUP
        e = np.linalg.norm(e_vec)
        eps = 0.5 * vmag**2 - GM_JUP / rmag
        a = -GM_JUP / (2.0 * eps) if abs(eps) > 1e-18 else np.inf
        inc = np.rad2deg(np.arccos(np.clip(h[2] / hmag, -1.0, 1.0)))
        om = np.rad2deg(np.arccos(np.clip(n[0] / max(nmag, 1e-15), -1.0, 1.0)))
        if n[1] < 0: om = 360.0 - om
        w = np.rad2deg(np.arccos(np.clip(np.dot(n, e_vec) / max(nmag * e, 1e-15), -1.0, 1.0)))
        if e_vec[2] < 0: w = 360.0 - w
        nu = np.rad2deg(np.arccos(np.clip(np.dot(e_vec, r) / max(e * rmag, 1e-15), -1.0, 1.0)))
        if np.dot(r, v) < 0: nu = 360.0 - nu
        if a > 0 and e < 1.0:
            E = 2.0 * np.arctan2(np.sqrt(1.0 - e) * np.sin(np.deg2rad(nu)/2.0), np.sqrt(1.0 + e) * np.cos(np.deg2rad(nu)/2.0))
            M = np.rad2deg((E - e * np.sin(E)) % (2.0 * np.pi))
            P = 2.0 * np.pi * np.sqrt(a**3 / GM_JUP)
        else:
            M = np.nan; P = np.nan
        return {
            "a_au": float(a), "a_km": float(a * AU_KM), "e": float(e), "i": float(inc),
            "om": float(om % 360.0), "w": float(w % 360.0), "M": float(M % 360.0) if not np.isnan(M) else np.nan,
            "q_km": float(a * (1.0 - e) * AU_KM), "Q_km": float(a * (1.0 + e) * AU_KM), "P_d": float(P),
            "bound": bool(eps < 0 and 0.01 < a < 0.40 and e < 0.85),
        }

    def _fast_rk4_endpoints(self, t0, y0, t_targets):
        """Ultra-fast 6-step RK4 propagator for initial grid screening (~50x faster than solve_ivp)."""
        y = y0.copy()
        t = t0
        out = {}
        t_sorted = sorted(t_targets)
        for tt in t_sorted:
            dt_tot = tt - t
            n_steps = max(2, int(abs(dt_tot) / 6.0) + 1)
            h = dt_tot / n_steps
            for _ in range(n_steps):
                r1, v1 = y[:3], y[3:]
                a1 = self.accel(t, r1)
                r2, v2 = r1 + 0.5*h*v1, v1 + 0.5*h*a1
                a2 = self.accel(t + 0.5*h, r2)
                r3, v3 = r1 + 0.5*h*v2, v1 + 0.5*h*a2
                a3 = self.accel(t + 0.5*h, r3)
                r4, v4 = r1 + h*v3, v1 + h*a3
                a4 = self.accel(t + h, r4)
                y = np.concatenate([r1 + (h/6.0)*(v1 + 2*v2 + 2*v3 + v4), v1 + (h/6.0)*(a1 + 2*a2 + 2*a3 + a4)])
                t += h
            out[tt] = y.copy()
        return out

    def fit_observations(self, obs_list, t0_jd=None, y0_init=None, return_both_mirrors=False, compute_cov=True, max_nfev=45):
        """
        Fit a full N-body Jovicentric orbit to obs_list = [{'mjd', 'ra', 'dec'}, ...].
        If y0_init is provided (at t0_jd), skips grid search and warm-starts LM directly.
        If return_both_mirrors=True, returns list of up to 2 distinct bound solutions (front & back).
        """
        obs_list = sorted(obs_list, key=lambda o: o["mjd"])
        n = len(obs_list)
        r_obs = []
        t_tdb = []
        u_vec = []
        ra_rad = np.deg2rad([o["ra"] for o in obs_list])
        dec_rad = np.deg2rad([o["dec"] for o in obs_list])
        for o, ra, dec in zip(obs_list, ra_rad, dec_rad):
            ro, jt = self.obs_ssb_pos(o["mjd"])
            r_obs.append(ro); t_tdb.append(jt)
            u_vec.append(np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]))
        r_obs = np.array(r_obs); t_tdb = np.array(t_tdb); u_vec = np.array(u_vec)
        
        if t0_jd is None:
            t0_jd = float(np.median(t_tdb))
        dt_span = t_tdb[-1] - t_tdb[0]

        if y0_init is not None:
            seeds = [np.asarray(y0_init, dtype=float)]
        else:
            if dt_span > 65.0:
                idx1 = int(np.argmin(np.abs((t_tdb - t_tdb[0]) - 40.0)))
                if idx1 == 0: idx1 = n - 1
            else:
                idx1 = n - 1
            rj0 = self.sp_jup(t_tdb[0])
            rj1 = self.sp_jup(t_tdb[idx1])
            d0_nom = np.linalg.norm(rj0 - r_obs[0])
            d1_nom = np.linalg.norm(rj1 - r_obs[idx1])
            dt_init = t_tdb[idx1] - t_tdb[0]
            
            # Fast RK4 grid over z0, z1 in [-0.24, +0.24] AU with Picard/Lambert correction!
            # Keep best seeds across 3 topological branches: prograde (hz>=0), retrograde-front (hz<0, z0>=0), retrograde-back (hz<0, z0<0)
            best_prog = (1e18, None)
            best_rf = (1e18, None)
            best_rb = (1e18, None)
            zs = np.linspace(-0.24, 0.24, 13)
            # Check endpoints + inner points (captures night-1 and night-2 velocities!)
            check_idxs = list(range(n)) if n <= 9 else sorted(set([0, min(2, n-1), idx1 // 2, max(0, idx1-1), idx1, n - 1]))
            t_em_check = [t_tdb[idx] - d0_nom / C_AU_DAY for idx in check_idxs]
            t_end_em = t_tdb[idx1] - d1_nom / C_AU_DAY
            t_targets = sorted(set(t_em_check + [t0_jd]))
            t_start_em = t_tdb[0] - d0_nom / C_AU_DAY
            rj_em = {tt: self.sp_jup(tt) for tt in t_em_check}
            n_picard = 2 if dt_init > 38.0 else 1
            for z0 in zs:
                rho0 = (r_obs[0] + (d0_nom + z0) * u_vec[0]) - rj0
                r0_n = np.linalg.norm(rho0)
                if r0_n > 0.36 or r0_n < 0.015:
                    continue
                dz_max = min(0.24, max(0.003, 0.0022 * dt_init))
                z1_lo = max(-0.24, z0 - dz_max)
                z1_hi = min(0.24, z0 + dz_max)
                for z1 in np.linspace(z1_lo, z1_hi, 13):
                    rho1 = (r_obs[idx1] + (d1_nom + z1) * u_vec[idx1]) - rj1
                    r1_n = np.linalg.norm(rho1)
                    if r1_n > 0.36 or r1_n < 0.015:
                        continue
                    # Endpoint average acceleration avoids passing too close to Jupiter on curved inner orbits!
                    a0_g = self.accel(t_tdb[0], rho0)
                    a1_g = self.accel(t_tdb[idx1], rho1)
                    v0 = (rho1 - rho0) / dt_init - 0.5 * (0.5 * (a0_g + a1_g)) * dt_init
                    eps = 0.5 * np.dot(v0, v0) - GM_JUP / r0_n
                    if eps >= 0.15 * GM_JUP / r0_n:
                        continue
                    try:
                        # Picard/Lambert refinement so RK4 hits rho1 accurately for inner moons & 60d gaps!
                        for _ in range(n_picard):
                            st1 = self._fast_rk4_endpoints(t_start_em, np.concatenate([rho0, v0]), [t_end_em])
                            v0 = v0 + (rho1 - st1[t_end_em][:3]) / dt_init
                        if 0.5 * np.dot(v0, v0) - GM_JUP / r0_n >= 0:
                            continue
                        states = self._fast_rk4_endpoints(t_start_em, np.concatenate([rho0, v0]), t_targets)
                        err2 = 0.0
                        for idx, tt in zip(check_idxs, t_em_check):
                            dvec = (rj_em[tt] + states[tt][:3]) - r_obs[idx]
                            dist = np.linalg.norm(dvec)
                            ra_c = np.arctan2(dvec[1], dvec[0]) % (2*np.pi)
                            dec_c = np.arcsin(np.clip(dvec[2]/dist, -1, 1))
                            dra = ((ra_rad[idx] - ra_c + np.pi) % (2*np.pi) - np.pi) * np.cos(dec_rad[idx])
                            ddec = dec_rad[idx] - dec_c
                            err2 += dra**2 + ddec**2
                        # Ecliptic angular momentum z-component separates prograde vs retrograde!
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
            if not seeds:
                return [] if return_both_mirrors else None
        
        # Full N-body Levenberg-Marquardt differential correction
        scale = np.array([1e-3, 1e-3, 1e-3, 1e-5, 1e-5, 1e-5])
        all_results = []
        best_result = None
        for y_seed in seeds:
            rtol_lm = 1e-10 if compute_cov else 1e-8
            atol_lm = 1e-12 if compute_cov else 1e-10
            def res_fn(p):
                y = y_seed + p * scale
                ev = self.propagate(t0_jd, y, t_tdb[0], t_tdb[-1], rtol=rtol_lm, atol=atol_lm)
                out = np.empty(2 * n)
                for i in range(n):
                    tau = 0.025
                    for _ in range(2):
                        t_em = t_tdb[i] - tau
                        dvec = (self.sp_jup(t_em) + ev(t_em)[:3]) - r_obs[i]
                        dist = np.linalg.norm(dvec)
                        tau = dist / C_AU_DAY
                    ra_c = np.arctan2(dvec[1], dvec[0]) % (2*np.pi)
                    dec_c = np.arcsin(np.clip(dvec[2]/dist, -1, 1))
                    dra = ((ra_rad[i] - ra_c + np.pi) % (2*np.pi) - np.pi) * np.cos(dec_rad[i])
                    ddec = dec_rad[i] - dec_c
                    out[2*i] = np.rad2deg(dra) * 3600.0
                    out[2*i + 1] = np.rad2deg(ddec) * 3600.0
                return out
            try:
                sol = least_squares(res_fn, np.zeros(6), method="lm", xtol=1e-9, ftol=1e-9, diff_step=1e-5, max_nfev=max_nfev)
            except Exception:
                continue
            y_fit = y_seed + sol.x * scale
            res_arcsec = res_fn(sol.x)
            dra_a = res_arcsec[0::2]; ddec_a = res_arcsec[1::2]
            rms_2d = float(np.sqrt(np.mean(dra_a**2 + ddec_a**2)))
            rms_ra = float(np.sqrt(np.mean(dra_a**2)))
            rms_dec = float(np.sqrt(np.mean(ddec_a**2)))
            el = self.state_to_jovicentric_elements(y_fit[:3], y_fit[3:])
            dof = max(1, len(res_arcsec) - 6)
            s2 = max(0.05**2, np.sum(res_arcsec**2) / dof)
            if compute_cov:
                try:
                    cov_p = np.linalg.inv(sol.jac.T @ sol.jac) * s2
                    cov_y = np.outer(scale, scale) * cov_p
                    rng = np.random.default_rng(7)
                    samps = rng.multivariate_normal(y_fit, cov_y, size=200)
                    a_s = [self.state_to_jovicentric_elements(s[:3], s[3:])["a_km"] for s in samps]
                    e_s = [self.state_to_jovicentric_elements(s[:3], s[3:])["e"] for s in samps]
                    i_s = [self.state_to_jovicentric_elements(s[:3], s[3:])["i"] for s in samps]
                    sig = {"a_km": float(np.std(a_s)), "e": float(np.std(e_s)), "i": float(np.std(i_s))}
                except Exception:
                    sig = {"a_km": np.nan, "e": np.nan, "i": np.nan}
            else:
                sig = {"a_km": np.nan, "e": np.nan, "i": np.nan}
            res_obj = {
                "epoch_jd": t0_jd, "y_fit": y_fit.tolist(), "elements": el, "sigma": sig,
                "rms_2d": rms_2d, "rms_ra": rms_ra, "rms_dec": rms_dec,
                "arc_days": float(dt_span), "n_obs": n,
            }
            if el["bound"]:
                all_results.append(res_obj)
            if best_result is None or (el["bound"] and not best_result["elements"]["bound"]) or (el["bound"] == best_result["elements"]["bound"] and rms_2d < best_result["rms_2d"]):
                best_result = res_obj
        if return_both_mirrors:
            return all_results
        return best_result

def compute_absmag_H(mags_R, mjds, dyn, G=0.15, V_minus_R=0.45):
    """Compute HG absolute magnitudes H_R and H_V from apparent R_C magnitudes."""
    H_Rs = []
    for m, mjd in zip(mags_R, mjds):
        if m is None or not np.isfinite(m): continue
        r_obs, jd_tdb = dyn.obs_ssb_pos(mjd)
        r_j = dyn.sp_jup(jd_tdb)
        r_s = dyn.sp_sun(jd_tdb)
        vec_sun = r_j - r_s
        vec_obs = r_j - r_obs
        r_helio = np.linalg.norm(vec_sun)
        delta = np.linalg.norm(vec_obs)
        cos_a = np.clip(np.dot(vec_sun, vec_obs) / (r_helio * delta), -1.0, 1.0)
        alpha = np.arccos(cos_a)  # phase angle in rad
        t_half = np.tan(0.5 * alpha)
        phi1 = np.exp(-3.33 * (t_half ** 0.63))
        phi2 = np.exp(-1.87 * (t_half ** 1.22))
        phase_corr = -2.5 * np.log10((1.0 - G) * phi1 + G * phi2)
        H_R = m - 5.0 * np.log10(r_helio * delta) - phase_corr
        H_Rs.append(H_R)
    H_R_med = float(np.median(H_Rs))
    return H_R_med, H_R_med + V_minus_R

def format_mpc80_line(desig, mjd_utc, ra_deg, dec_deg, mag=None, band="R", cat="V", stn="568", note="C", disc=" "):
    """Format a single observation into standard MPC 80-column format."""
    # Columns 1-12: designation (right-aligned or packed in cols 6-12 for provisional)
    d12 = f"{desig:>12s}"[:12]
    # Date: YYYY MM DD.ddddd (cols 16-32, 17 chars)
    mjd0 = datetime(1858, 11, 17)
    day_int = int(math.floor(mjd_utc))
    frac = mjd_utc - day_int
    dt = mjd0 + timedelta(days=day_int)
    dd = dt.day + frac
    date_str = f"{dt.year:4d} {dt.month:02d} {dd:08.5f} "
    # RA: HH MM SS.dd (cols 33-44, 12 chars)
    ra_h = (ra_deg % 360.0) / 15.0
    rh = int(ra_h); rm = int((ra_h - rh) * 60.0); rs = ((ra_h - rh) * 60.0 - rm) * 60.0
    if rs >= 59.995:
        rs = 0.0; rm += 1
        if rm >= 60: rm = 0; rh = (rh + 1) % 24
    ra_str = f"{rh:02d} {rm:02d} {rs:05.2f} "
    # Dec: sDD MM SS.d (cols 45-56, 12 chars)
    sign = "+" if dec_deg >= 0 else "-"
    ad = abs(dec_deg)
    ddg = int(ad); dm = int((ad - ddg) * 60.0); ds = ((ad - ddg) * 60.0 - dm) * 60.0
    if ds >= 59.95:
        ds = 0.0; dm += 1
        if dm >= 60: dm = 0; ddg += 1
    dec_str = f"{sign}{ddg:02d} {dm:02d} {ds:04.1f} "
    # Cols 57-65: 9 spaces; Cols 66-71: mag (5 chars) + band (1 char)
    if mag is not None and np.isfinite(mag):
        mag_str = f"{mag:5.1f}{band:1s}"
    else:
        mag_str = "      "
    # Col 72: catalog code ('V' = Gaia DR3), Cols 73-77: 5 spaces, Cols 78-80: observatory code
    line = f"{d12}{disc:1s} {note:1s}{date_str}{ra_str}{dec_str}{' '*9}{mag_str}{cat:1s}{' '*5}{stn:3s}"
    assert len(line) == 80, f"Bad MPC80 length {len(line)}: {line!r}"
    return line
