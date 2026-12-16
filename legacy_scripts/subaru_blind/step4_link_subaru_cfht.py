import os
import sys
import csv
import glob
import json
import time
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = os.path.join(PROJ, "subaru_blind")
sys.path.insert(0, PROJ)
import jup_orbit as jo

class JupDynamics0103(jo.JupDynamics):
    """N-body Jupiter dynamics spanning 2001-Nov-01 through 2003-Jul-01."""
    def __init__(self):
        ts, rs, _ = jo._load_vec("vec0103_sun.txt")
        tj, rj, vj = jo._load_vec("vec0103_jup.txt")
        tsa, rsa, _ = jo._load_vec("vec0103_sat.txt")
        tu, ru, _ = jo._load_vec("vec0103_ura.txt")
        tn, rn, _ = jo._load_vec("vec0103_nep.txt")
        te, re, _ = jo._load_vec("vec0103_earth.txt")
        self.sp_sun = CubicSpline(ts, rs)
        self.sp_jup = CubicSpline(tj, rj)
        self.sp_vjup = CubicSpline(tj, vj)
        self.sp_sat = CubicSpline(tsa, rsa)
        self.sp_ura = CubicSpline(tu, ru)
        self.sp_nep = CubicSpline(tn, rn)
        self.sp_ear = CubicSpline(te, re)

def exact_jup_pos_vel(mjd_utc, dyn):
    def jup_rd(mjd):
        ro, jt = dyn.obs_ssb_pos(mjd)
        tau = 0.025
        for _ in range(2):
            dv = dyn.sp_jup(jt - tau) - ro
            dist = np.linalg.norm(dv)
            tau = dist / jo.C_AU_DAY
        ra = np.rad2deg(np.arctan2(dv[1], dv[0]) % (2.0 * np.pi))
        dec = np.rad2deg(np.arcsin(np.clip(dv[2] / dist, -1.0, 1.0)))
        return ra, dec
    dt_h = 0.25
    r0, d0 = jup_rd(mjd_utc)
    rp, dp = jup_rd(mjd_utc + dt_h / 24.0)
    rm, dm = jup_rd(mjd_utc - dt_h / 24.0)
    cosd = np.cos(np.deg2rad(d0))
    vra = ((rp - rm + 180.0) % 360.0 - 180.0) * cosd * 3600.0 / (2.0 * dt_h)
    vdec = (dp - dm) * 3600.0 / (2.0 * dt_h)
    return r0, d0, vra, vdec

def radec_to_tan(ra, dec, ra0, dec0):
    ra_r, dec_r = np.deg2rad(ra), np.deg2rad(dec)
    ra0_r, dec0_r = np.deg2rad(ra0), np.deg2rad(dec0)
    dra = ra_r - ra0_r
    sd, cd = np.sin(dec_r), np.cos(dec_r)
    sd0, cd0 = np.sin(dec0_r), np.cos(dec0_r)
    denom = sd0 * sd + cd0 * cd * np.cos(dra)
    xi = (cd * np.sin(dra)) / denom * 206264.806247
    eta = (cd0 * sd - sd0 * cd * np.cos(dra)) / denom * 206264.806247
    return xi, eta

def is_physically_valid_orbit(el, strict=True):
    if not el["bound"]:
        return False
    a_mkm = el["a_km"] / 1e6
    e = el["e"]
    inc = el["i"]
    q_mkm = el["q_km"] / 1e6
    Q_mkm = el["Q_km"] / 1e6
    if not strict:
        return (4.5 <= a_mkm <= 45.0) and (e < 0.78) and (q_mkm > 3.0) and (Q_mkm < 60.0)
    if 58.0 <= inc <= 132.0:
        return False
    if inc < 60.0:
        return (5.5 <= a_mkm <= 21.0) and (e < 0.58) and (q_mkm > 4.2) and (Q_mkm < 28.0)
    else:
        return (13.5 <= a_mkm <= 33.0) and (e < 0.62) and (q_mkm > 7.5) and (Q_mkm < 44.0)

def load_cfht_unknown_tracklets(dyn):
    """Load all CLEAN independent blind CFHT 2003 unknown tracklets from all_tracklets.csv."""
    trks = []
    with open(os.path.join(PROJ, "all_tracklets.csv")) as f:
        for r in csv.DictReader(f):
            if r["status"] != "UNKNOWN" or r["quality"] != "CLEAN":
                continue
            rms = float(r["rms_arcsec"])
            fwhm = float(r["fwhm_med_arcsec"])
            snr = float(r["snr_med"])
            if rms > 0.20 or fwhm > 2.5 or snr < 4.2:
                continue
            dets = []
            expnums = r["expnums"].split(",")
            for k in range(3):
                dets.append({
                    "obs_id": f"CFHT_{expnums[k] if k < len(expnums) else k}",
                    "stn": "T14",
                    "mjd": float(r[f"det{k}_mjd"]),
                    "ra": float(r[f"det{k}_ra"]),
                    "dec": float(r[f"det{k}_dec"]),
                    "mag": float(r[f"det{k}_mag"]),
                    "snr": snr,
                })
            mjd_m = float(r["mjd_mid"])
            ra_m = float(r["ra_mid_deg"])
            dec_m = float(r["dec_mid_deg"])
            vra = float(r["vra_arcsec_hr"])
            vdec = float(r["vdec_arcsec_hr"])
            jr, jd, jvra, jvdec = exact_jup_pos_vel(mjd_m, dyn)
            dx, dy = radec_to_tan(ra_m, dec_m, jr, jd)
            trks.append({
                "uid": f"CFHT_{r['trk_uid']}",
                "source": "CFHT",
                "epoch": "2003_CFHT",
                "mjd_mid": mjd_m,
                "ra_mid": ra_m,
                "dec_mid": dec_m,
                "vra": vra, "vdec": vdec,
                "dx_j": float(dx), "dy_j": float(dy),
                "dvx_j": float(vra - jvra), "dvy_j": float(vdec - jvdec),
                "mag_med": float(r["R_med"]),
                "snr_med": snr,
                "rms": rms,
                "n_nights": 1,
                "dets": dets,
            })
    return trks

def load_subaru_unknown_tracklets(dyn):
    """Load independent blind Subaru tracklets from step3."""
    with open(os.path.join(BASE, "subaru_tracklets.json")) as f:
        raw = json.load(f)
    out = {"2003_Mar": [], "2003_Feb": [], "2002_Jan": []}
    for t in raw:
        if t["known_moon"] is not None:
            continue
        ep = t["epoch"]
        is_tierA = t["layer"].startswith("A_") or (len(t["dets"]) >= 4 and t["n_nights"] >= 2)
        # Keep Tier-A (all >=3 on 1 night OR >=4 across 2 nights) PLUS very clean high-SNR 2+1 pairs in March (snr>=11, rms<=0.10)
        if ep == "2003_Mar" and not is_tierA:
            if not (t["snr_med"] >= 11.0 and t["rms_2n"] <= 0.10):
                continue
        if ep == "2003_Feb" and not is_tierA:
            continue
        if ep == "2002_Jan" and not is_tierA:
            if not (t["snr_med"] >= 10.0 and t["rms_2n"] <= 0.10):
                continue
        mjd_m = t["mjd_mid"]
        jr, jd, jvra, jvdec = exact_jup_pos_vel(mjd_m, dyn)
        dx, dy = radec_to_tan(t["ra_mid"], t["dec_mid"], jr, jd)
        dets = [
            {
                "obs_id": d["obs_id"], "stn": "T09",
                "mjd": float(d["mjd"]), "ra": float(d["ra"]), "dec": float(d["dec"]),
                "mag": float(d["mag"]), "snr": float(d["snr"]),
            }
            for d in t["dets"]
        ]
        out[ep].append({
            "uid": t["id"],
            "source": "SUBARU",
            "epoch": ep,
            "layer": t["layer"],
            "is_tierA": is_tierA,
            "mjd_mid": mjd_m,
            "ra_mid": t["ra_mid"],
            "dec_mid": t["dec_mid"],
            "vra": t["vra"], "vdec": t["vdec"],
            "dx_j": float(dx), "dy_j": float(dy),
            "dvx_j": float(t["vra"] - jvra), "dvy_j": float(t["vdec"] - jvdec),
            "mag_med": t["mag_med"],
            "snr_med": t["snr_med"],
            "rms": t["rms_2n"],
            "n_nights": t["n_nights"],
            "dets": dets,
        })
    return out

def kinematic_compatible(t1, t2):
    dt_day = t2["mjd_mid"] - t1["mjd_mid"]
    adt = abs(dt_day)
    if adt < 0.7 or adt > 75.0:
        return False
    # Magnitude consistency (Subaru R vs CFHT r/R)
    if abs(t1["mag_med"] - t2["mag_med"]) > 1.35:
        return False
    dt_hr = dt_day * 24.0
    vx_bar = (t2["dx_j"] - t1["dx_j"]) / dt_hr
    vy_bar = (t2["dy_j"] - t1["dy_j"]) / dt_hr
    v_bar = np.hypot(vx_bar, vy_bar)
    if v_bar > 4.4:
        return False
    # Velocity change bound due to Jupiter's gravity over dt_day:
    err1 = 0.35 if t1["n_nights"] >= 2 else 0.90
    err2 = 0.35 if t2["n_nights"] >= 2 else 0.90
    dv_acc = 0.06 * adt + 0.0006 * (adt**2)
    dv1 = np.hypot(vx_bar - t1["dvx_j"], vy_bar - t1["dvy_j"])
    dv2 = np.hypot(vx_bar - t2["dvx_j"], vy_bar - t2["dvy_j"])
    if dv1 > (err1 + dv_acc) or dv2 > (err2 + dv_acc):
        return False
    vmx = 0.5 * (t1["dvx_j"] + t2["dvx_j"])
    vmy = 0.5 * (t1["dvy_j"] + t2["dvy_j"])
    dvm = np.hypot(vx_bar - vmx, vy_bar - vmy)
    if dvm > (0.55 * (err1 + err2) + 0.03 * adt + 0.0008 * adt**2):
        return False
    return True

# Worker globals for fast multiprocessing
_W_DYN = None
_W_ALL_POOL = None

def _init_worker(all_pool):
    global _W_DYN, _W_ALL_POOL
    _W_DYN = JupDynamics0103()
    _W_ALL_POOL = all_pool

def _fit_and_extend_pair(args):
    i_seed, j_cand = args
    ti = _W_ALL_POOL[i_seed]
    tj = _W_ALL_POOL[j_cand]
    obs_pair = ti["dets"] + tj["dets"]
    mirrors = _W_DYN.fit_observations(obs_pair, return_both_mirrors=True, compute_cov=False, max_nfev=28)
    mirrors = sorted(
        [f for f in mirrors if f["rms_2d"] <= 0.35 and is_physically_valid_orbit(f["elements"], strict=False)],
        key=lambda x: x["rms_2d"]
    )[:2]
    if not mirrors:
        return None

    best_chain = None
    for fit0 in mirrors:
        y0 = np.array(fit0["y_fit"])
        t0 = fit0["epoch_jd"]
        # Propagate across ALL of 2003 (MJD 52673 -> 52762)
        t_min = _W_DYN.mjd_utc_to_jd_tdb(52673.0)
        t_max = _W_DYN.mjd_utc_to_jd_tdb(52762.0)
        try:
            ev = _W_DYN.propagate(t0, y0, t_min, t_max, rtol=1e-9, atol=1e-11)
        except Exception:
            continue

        # Find all other tracklets in _W_ALL_POOL matching this orbit!
        dt_pair = abs(tj["mjd_mid"] - ti["mjd_mid"])
        matched_idxs = [i_seed, j_cand]
        for k, tk in enumerate(_W_ALL_POOL):
            if k == i_seed or k == j_cand:
                continue
            if abs(tk["mag_med"] - 0.5 * (ti["mag_med"] + tj["mag_med"])) > 1.8:
                continue
            # Quick check: skip if same night as an already matched tracklet from same source
            ra_p, dec_p, _ = _W_DYN.predict_radec(ev, tk["mjd_mid"])
            cosd = np.cos(np.deg2rad(dec_p))
            sep = np.hypot(((tk["ra_mid"] - ra_p + 180.0) % 360.0 - 180.0) * cosd, tk["dec_mid"] - dec_p) * 3600.0
            # Search tolerance scales gently with extrapolation beyond the initial pair
            dt_ext = min(abs(tk["mjd_mid"] - ti["mjd_mid"]), abs(tk["mjd_mid"] - tj["mjd_mid"]))
            tol = min(180.0, max(12.0, 12.0 + 25.0 * (dt_ext / max(dt_pair, 3.0))))
            if sep > tol:
                continue
            # Also check velocity consistency!
            ra_p2, dec_p2, _ = _W_DYN.predict_radec(ev, tk["mjd_mid"] + 0.5 / 24.0)
            vp_ra = ((ra_p2 - ra_p + 180.0) % 360.0 - 180.0) * cosd * 3600.0 * 2.0
            vp_dec = (dec_p2 - dec_p) * 3600.0 * 2.0
            if np.hypot(tk["vra"] - vp_ra, tk["vdec"] - vp_dec) > 1.8:
                continue
            # Trial refit with tk included!
            obs_try = []
            for m_i in matched_idxs + [k]:
                obs_try.extend(_W_ALL_POOL[m_i]["dets"])
            fit_try = _W_DYN.fit_observations(obs_try, t0_jd=t0, y0_init=y0, compute_cov=False, max_nfev=30)
            if fit_try is not None and fit_try["rms_2d"] <= 0.35 and is_physically_valid_orbit(fit_try["elements"], strict=False):
                matched_idxs.append(k)
                y0 = np.array(fit_try["y_fit"])
                t0 = fit_try["epoch_jd"]
                fit0 = fit_try
                try:
                    ev = _W_DYN.propagate(t0, y0, t_min, t_max, rtol=1e-9, atol=1e-11)
                except Exception:
                    break

        # Final high-precision fit with covariance on matched_idxs
        obs_all = []
        for m_i in matched_idxs:
            obs_all.extend(_W_ALL_POOL[m_i]["dets"])
        nights = set(int(o["mjd"]) for o in obs_all)
        arc = max(o["mjd"] for o in obs_all) - min(o["mjd"] for o in obs_all)
        if len(nights) >= 3 or arc >= 8.0:
            fit_fin = _W_DYN.fit_observations(obs_all, t0_jd=t0, y0_init=y0, compute_cov=True, max_nfev=45)
            if fit_fin is None:
                continue
            # Strict physical check if >=3 nights and arc >= 12d, else relaxed
            strict_ok = is_physically_valid_orbit(fit_fin["elements"], strict=(len(nights) >= 3 and arc >= 12.0))
            if fit_fin["rms_2d"] <= 0.35 and strict_ok:
                cand_obj = {
                    "matched_uids": sorted(_W_ALL_POOL[m_i]["uid"] for m_i in matched_idxs),
                    "sources": sorted(set(_W_ALL_POOL[m_i]["source"] for m_i in matched_idxs)),
                    "epochs": sorted(set(_W_ALL_POOL[m_i]["epoch"] for m_i in matched_idxs)),
                    "n_tracklets": len(matched_idxs),
                    "n_nights": len(nights),
                    "n_obs": len(obs_all),
                    "arc_days": round(arc, 2),
                    "rms_2d": round(fit_fin["rms_2d"], 4),
                    "rms_ra": round(fit_fin["rms_ra"], 4),
                    "rms_dec": round(fit_fin["rms_dec"], 4),
                    "elements": fit_fin["elements"],
                    "sigma": fit_fin["sigma"],
                    "epoch_jd": fit_fin["epoch_jd"],
                    "y_fit": fit_fin["y_fit"],
                    "mag_med": float(np.median([o["mag"] for o in obs_all])),
                    "obs": sorted(obs_all, key=lambda x: x["mjd"]),
                }
                if best_chain is None or (cand_obj["n_nights"], cand_obj["arc_days"], -cand_obj["rms_2d"]) > (best_chain["n_nights"], best_chain["arc_days"], -best_chain["rms_2d"]):
                    best_chain = cand_obj
    return best_chain

def main():
    t0 = time.time()
    dyn = JupDynamics0103()

    print("Loading independent blind Subaru & CFHT unknown tracklet pools...", flush=True)
    sub_by_ep = load_subaru_unknown_tracklets(dyn)
    cfht_trks = load_cfht_unknown_tracklets(dyn)
    print(f"  Subaru 2003_Mar unknown pool: {len(sub_by_ep['2003_Mar'])} (TierA={sum(t['is_tierA'] for t in sub_by_ep['2003_Mar'])})")
    print(f"  Subaru 2003_Feb unknown pool: {len(sub_by_ep['2003_Feb'])} (TierA={sum(t['is_tierA'] for t in sub_by_ep['2003_Feb'])})")
    print(f"  Subaru 2002_Jan unknown pool: {len(sub_by_ep['2002_Jan'])} (TierA={sum(t['is_tierA'] for t in sub_by_ep['2002_Jan'])})")
    print(f"  CFHT 2003 unknown pool:       {len(cfht_trks)}", flush=True)

    # Combined 2003 pool: [Subaru Mar] + [Subaru Feb] + [CFHT 2003]
    pool_2003 = sub_by_ep["2003_Mar"] + sub_by_ep["2003_Feb"] + cfht_trks
    n_mar = len(sub_by_ep["2003_Mar"])
    n_feb = len(sub_by_ep["2003_Feb"])
    n_sub = n_mar + n_feb

    # Build kinematic candidate pairs where AT LEAST ONE member is a Subaru 2003 tracklet!
    # Priority 1: Subaru Mar <-> CFHT (and Subaru Mar <-> Subaru Feb)
    # Priority 2: Subaru Feb <-> CFHT
    pairs_mar = []
    pairs_feb = []
    for i in range(n_mar):
        for j in range(n_mar, len(pool_2003)):
            if kinematic_compatible(pool_2003[i], pool_2003[j]):
                pairs_mar.append((i, j))
    for i in range(n_mar, n_sub):
        for j in range(n_sub, len(pool_2003)):
            if kinematic_compatible(pool_2003[i], pool_2003[j]):
                pairs_feb.append((i, j))

    print(f"\nKinematic pairs to N-body fit:", flush=True)
    print(f"  Phase 4A (Mar 2003 Subaru <-> CFHT & Feb Subaru): {len(pairs_mar)} pairs")
    print(f"  Phase 4B (Feb 2003 Subaru <-> CFHT):              {len(pairs_feb)} pairs", flush=True)

    all_pairs = pairs_mar + pairs_feb
    raw_links = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker, initargs=(pool_2003,)) as ex:
        futs = [ex.submit(_fit_and_extend_pair, p) for p in all_pairs]
        done = 0
        for f in as_completed(futs):
            done += 1
            res = f.result()
            if res is not None:
                raw_links.append(res)
            if done % 250 == 0 or done == len(all_pairs):
                print(f"  [{done:4d}/{len(all_pairs)}] raw valid links so far: {len(raw_links)} ({time.time()-t0:.1f}s)", flush=True)

    # Deduplicate chains (prefer more nights, more tracklets, longer arc, lower RMS)
    raw_links.sort(key=lambda x: (-x["n_nights"], -x["n_tracklets"], -x["arc_days"], x["rms_2d"]))
    unique_links = []
    used_uids = set()
    for lk in raw_links:
        u_set = set(lk["matched_uids"])
        if len(u_set & used_uids) >= 2:
            continue
        # Also skip if it shares a Subaru tracklet already used in a strictly better link
        sub_uids = {u for u in u_set if u.startswith("SUB_")}
        if sub_uids and (sub_uids & used_uids):
            continue
        used_uids |= u_set
        unique_links.append(lk)

    out_path = os.path.join(BASE, "subaru_cfht_links_raw.json")
    with open(out_path, "w") as f:
        json.dump(unique_links, f, indent=1)

    print(f"\n=== UNIQUE SUBARU+CFHT 2003 LINKAGES: {len(unique_links)} (in {time.time()-t0:.1f}s) ===", flush=True)
    for idx, lk in enumerate(unique_links):
        el = lk["elements"]
        H_R, H_V = jo.compute_absmag_H([o["mag"] for o in lk["obs"]], [o["mjd"] for o in lk["obs"]], dyn)
        lk["H_R"] = round(H_R, 2); lk["H_V"] = round(H_V, 2)
        sub_u = [u for u in lk["matched_uids"] if u.startswith("SUB_")]
        cfh_u = [u for u in lk["matched_uids"] if u.startswith("CFHT_")]
        print(f"  #{idx+1:02d} {lk['n_nights']}n {lk['n_obs']:2d}obs arc={lk['arc_days']:5.1f}d rms={lk['rms_2d']:.3f}\" R={lk['mag_med']:5.2f} H_R={H_R:4.1f} | a={el['a_km']/1e6:5.2f}Mkm e={el['e']:.3f} i={el['i']:5.1f}d | SUB={sub_u} CFHT={len(cfh_u)}")

    with open(out_path, "w") as f:
        json.dump(unique_links, f, indent=1)

if __name__ == "__main__":
    main()
