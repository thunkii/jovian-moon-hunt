import os, sys, json, time, warnings
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
CAT_DIR = f"{BASE}/catalogs"
sys.path.insert(0, PROJ)
sys.path.insert(0, BASE)

import jup_orbit as jo
from step3_find_tracklets import radec_to_tan, load_jup_ephem, jup_state, point_in_frame, fit_linear_tracklet
from step4_link_subaru_cfht import JupDynamics0103

def load_known_moons_vel():
    moons = {}
    for tag, path in [
        ("2002", os.path.join(BASE, "known_jup_moons_2002.json")),
        ("2003", os.path.join(PROJ, "known_jup_moons_2003.json")),
    ]:
        with open(path) as f: raw = json.load(f)
        moons[tag] = {}
        for cid, m in raw.items():
            mjds = np.array(m["mjd"])
            moons[tag][cid] = {
                "name": m["name"], "cid": cid,
                "mjd_min": float(mjds[0]), "mjd_max": float(mjds[-1]),
                "sp_ra": CubicSpline(mjds, m["ra"]),
                "sp_dec": CubicSpline(mjds, m["dec"]),
            }
    return moons

def match_known_moon_smart(mjd, ra, dec, vra, vdec, known_moons):
    """Match within 20\" directly, OR within 150\" if velocity also agrees within 0.70 \"/hr!"""
    tag = "2002" if mjd < 52500 else "2003"
    cosd = np.cos(np.deg2rad(dec))
    best = (1e9, None, None, 99.0)
    dt_h = 0.25
    for cid, m in known_moons[tag].items():
        if not (m["mjd_min"] <= mjd <= m["mjd_max"]): continue
        rm = float(m["sp_ra"](mjd)); dm = float(m["sp_dec"](mjd))
        d = float(np.hypot((ra - rm) * cosd, dec - dm) * 3600.0)
        if d > 150.0: continue
        # Compute known moon sky velocity
        rp = float(m["sp_ra"](mjd + dt_h/24.0)); dp = float(m["sp_dec"](mjd + dt_h/24.0))
        rn = float(m["sp_ra"](mjd - dt_h/24.0)); dn = float(m["sp_dec"](mjd - dt_h/24.0))
        vrm = ((rp - rn + 180.0) % 360.0 - 180.0) * cosd * 3600.0 / (2.0 * dt_h)
        vdm = (dp - dn) * 3600.0 / (2.0 * dt_h)
        dv = float(np.hypot(vra - vrm, vdec - vdm))
        if (d <= 20.0 and dv <= 2.5) or (d <= 150.0 and dv <= 0.70):
            if d < best[0]:
                best = (d, m["name"], cid, dv)
    if best[1] is not None:
        return best[1], best[2], best[0], best[3]
    return None, None, 1e9, 99.0

def is_bound_possible(ra, dec, vra, vdec, mjd, jup_ephem):
    """Fast exact physics check: is projected sky velocity relative to Jupiter below escape velocity at r >= R_proj?"""
    jra, jdec, jvra, jvdec, jdel = jup_state(jup_ephem, mjd)
    cosd = np.cos(np.deg2rad(dec))
    sep_rad = np.deg2rad(np.hypot((ra - jra) * cosd, dec - jdec))
    r_proj_km = max(sep_rad * jdel * jo.AU_KM, 1.0e6)
    # Max projected speed of a bound orbit at r >= r_proj: v_esc = sqrt(2 * GM_J / r_proj)
    v_esc_kms = np.sqrt(2.0 * 126712764.1 / r_proj_km)
    v_esc_arcsec_hr = (v_esc_kms * 3600.0) / (jdel * jo.AU_KM) * 206264.806247
    dv = np.hypot(vra - jvra, vdec - jvdec)
    # Allow 0.55 "/hr velocity measurement margin (for short 1-hr tracklets)
    return dv <= (v_esc_arcsec_hr + 0.55)

def load_and_fix_catalog(meta, btree11=None, btree13=None):
    d = np.load(os.path.join(CAT_DIR, f"{meta['obs_id']}.npz"))
    mag = d["mag"].astype(np.float64).copy()
    ccd = d["ccd"]
    # Fix bad PHOTZP CCDs (median mag < 10 -> add frame zp_med)
    for c_id in np.unique(ccd):
        sel = ccd == c_id
        if np.median(mag[sel]) < 10.0:
            mag[sel] += float(meta["zp_med"])
    snr = d["snr"].astype(np.float64)
    r50 = d["r50"].astype(np.float64)
    elong = d["elong"].astype(np.float64)
    # Frame stellar PSF r50
    st_sel = (snr > 25) & (snr < 350) & (d["peak"] < 22000) & (r50 > 0.9) & (r50 < 5.0) & (elong < 1.5)
    r50_star = float(np.median(r50[st_sel])) if np.sum(st_sel) >= 15 else max(1.5, meta["fwhm_arcsec"] / 0.40)

    # Bright-star halo mask (only immediate saturated core of very bright G < 10.5 stars!)
    ra = d["ra"].astype(np.float64)
    dec = d["dec"].astype(np.float64)
    near_bright = np.zeros(len(ra), dtype=bool)
    if btree11 is not None and meta["epoch"] != "2002_Jan":
        pts = np.column_stack([ra * np.cos(np.deg2rad(18.0)), dec])
        d11, _ = btree11.query(pts)
        near_bright = (d11 < 22.0 / 3600.0)

    return {
        "meta": meta, "obs_id": meta["obs_id"], "mjd": float(meta["mjd_mid"]),
        "ra": ra, "dec": dec, "mag": mag, "snr": snr, "r50": r50, "elong": elong,
        "peak": d["peak"].astype(np.float64), "ccd": ccd, "x": d["x"], "y": d["y"],
        "r50_star": r50_star, "near_bright": near_bright,
    }

def group_night_pointings(frames):
    by_night = defaultdict(list)
    for m in frames:
        by_night[int(m["mjd_mid"])].append(m)
    groups = []
    for night in sorted(by_night):
        f_list = sorted(by_night[night], key=lambda x: x["mjd_mid"])
        rad = 0.40 if night == 52705 else 0.12
        clusters = []
        for m in f_list:
            placed = False
            for cl in clusters:
                ra_c = np.mean([x["ra_center"] for x in cl])
                dec_c = np.mean([x["dec_center"] for x in cl])
                if np.hypot((m["ra_center"] - ra_c) * np.cos(np.deg2rad(dec_c)), m["dec_center"] - dec_c) < rad:
                    cl.append(m); placed = True; break
            if not placed:
                clusters.append([m])
        for ci, cl in enumerate(clusters):
            groups.append((night, ci, cl))
    return groups

def filter_moving_sources_tuned(cats, all_trees_epoch, stat_rad=1.10, snr_min=3.5):
    """
    Remove stationary stars against ALL frames in the epoch >=10 min away,
    apply adaptive PSF r50 cut + bright-star halo mask + local halo-knot density filter!
    """
    ra0 = float(np.median(cats[0]["ra"]))
    dec0 = float(np.median(cats[0]["dec"]))
    pts = []
    moving = []
    for c in cats:
        xi, eta = radec_to_tan(c["ra"], c["dec"], ra0, dec0)
        p = np.column_stack([xi, eta])
        pts.append(p)
        n = len(c["ra"])
        is_stat = np.zeros(n, dtype=bool)
        # Check ALL overlapping frames in the epoch >= 10 min away!
        for oid2, (c2, tr2, tra2, tdec2) in all_trees_epoch.items():
            if oid2 == c["obs_id"]: continue
            if abs(c2["mjd"] - c["mjd"]) * 1440.0 < 10.0: continue
            m2 = c2["meta"]; m1 = c["meta"]
            if m2["ra_max"] < m1["ra_min"] or m2["ra_min"] > m1["ra_max"] or m2["dec_max"] < m1["dec_min"] or m2["dec_min"] > m1["dec_max"]:
                continue
            xi2, eta2 = radec_to_tan(c["ra"], c["dec"], tra2, tdec2)
            dist, _ = tr2.query(np.column_stack([xi2, eta2]))
            is_stat |= (dist < stat_rad)

        r_lo = max(0.80, 0.45 * c["r50_star"])
        r_hi = min(6.0, 2.20 * c["r50_star"])
        psf_ok = (c["snr"] >= snr_min) & (c["r50"] >= r_lo) & (c["r50"] <= r_hi) & (c["elong"] <= 3.0) & (~c["near_bright"])
        cand_idx = np.where((~is_stat) & psf_ok)[0]
        moving.append(cand_idx)
    return ra0, dec0, pts, moving

def make_det(c, idx):
    return {
        "obs_id": c["obs_id"], "mjd": float(c["mjd"]),
        "ra": float(c["ra"][idx]), "dec": float(c["dec"][idx]),
        "mag": float(c["mag"][idx]), "snr": float(c["snr"][idx]),
        "r50": float(c["r50"][idx]), "r50_ratio": round(float(c["r50"][idx] / c["r50_star"]), 2),
        "elong": float(c["elong"][idx]), "ccd": int(c["ccd"][idx]),
        "x": float(c["x"][idx]), "y": float(c["y"][idx]), "idx": int(idx),
    }

def find_deep_triplets(cats, all_trees_epoch, jup_ephem, v_tol=4.3, rms_max=0.45):
    cats = sorted(cats, key=lambda c: c["mjd"])
    n = len(cats)
    if n < 3: return []
    ra0, dec0, pts, moving = filter_moving_sources_tuned(cats, all_trees_epoch, stat_rad=0.90, snr_min=3.5)
    t_mid = float(np.mean([c["mjd"] for c in cats]))
    _, _, vra_j, vdec_j, _ = jup_state(jup_ephem, t_mid)
    mov_pts = [pts[k][moving[k]] for k in range(n)]
    mov_trees = [cKDTree(p) if len(p) > 0 else None for p in mov_pts]

    raw = []
    for i in range(n - 1):
        if len(mov_pts[i]) == 0: continue
        for j in range(i + 1, n):
            dt_ij = (cats[j]["mjd"] - cats[i]["mjd"]) * 24.0
            if dt_ij < 0.15 or len(mov_pts[j]) == 0: continue
            dx_e = vra_j * dt_ij; dy_e = vdec_j * dt_ij
            r_srch = v_tol * dt_ij + 0.6
            for ai in range(len(mov_pts[i])):
                nbrs_j = mov_trees[j].query_ball_point(mov_pts[i][ai] + np.array([dx_e, dy_e]), r_srch)
                if not nbrs_j: continue
                idx_i = moving[i][ai]; mag_i = float(cats[i]["mag"][idx_i])
                for bj in nbrs_j:
                    idx_j = moving[j][bj]; mag_j = float(cats[j]["mag"][idx_j])
                    if abs(mag_j - mag_i) > 1.25: continue
                    v_ij = (mov_pts[j][bj] - mov_pts[i][ai]) / dt_ij
                    if np.hypot(v_ij[0] - vra_j, v_ij[1] - vdec_j) > v_tol: continue
                    matched = {i: idx_i, j: idx_j}
                    for k in range(n):
                        if k == i or k == j or mov_trees[k] is None: continue
                        dt_ki = (cats[k]["mjd"] - cats[i]["mjd"]) * 24.0
                        pred_k = mov_pts[i][ai] + v_ij * dt_ki
                        tol_k = min(1.8, max(0.85, 0.55 + 0.35 * abs(dt_ki) / max(dt_ij, 0.25)))
                        nbrs_k = mov_trees[k].query_ball_point(pred_k, tol_k)
                        if not nbrs_k: continue
                        best_k, best_d = None, 1e9
                        for ck in nbrs_k:
                            idx_k = moving[k][ck]
                            if abs(float(cats[k]["mag"][idx_k]) - 0.5 * (mag_i + mag_j)) > 1.25: continue
                            d = float(np.linalg.norm(mov_pts[k][ck] - pred_k))
                            if d < best_d: best_d = d; best_k = idx_k
                        if best_k is not None:
                            matched[k] = best_k
                    if len(matched) >= 3:
                        ks = sorted(matched.keys())
                        ts = np.array([cats[k]["mjd"] for k in ks])
                        xis = np.array([pts[k][matched[k], 0] for k in ks])
                        etas = np.array([pts[k][matched[k], 1] for k in ks])
                        mags = np.array([cats[k]["mag"][matched[k]] for k in ks])
                        snrs = np.array([cats[k]["snr"][matched[k]] for k in ks])
                        vx, vy, rms, max_res, _, _ = fit_linear_tracklet(ts, xis, etas)
                        dv = float(np.hypot(vx - vra_j, vy - vdec_j))
                        span_hr = float((ts[-1] - ts[0]) * 24.0)
                        if rms <= rms_max and max_res <= 0.70 and dv <= v_tol and span_hr >= 0.30 and float(np.ptp(mags)) <= 1.35 and float(np.median(snrs)) >= 3.7:
                            dets = [make_det(cats[k], matched[k]) for k in ks]
                            raw.append({
                                "sig": tuple((d["obs_id"], d["idx"]) for d in dets),
                                "dets": dets, "vra": vx, "vdec": vy, "dv_jup": dv,
                                "rms": rms, "mag_med": float(np.median(mags)),
                                "snr_med": float(np.median(snrs)), "span_hr": span_hr,
                            })
    raw.sort(key=lambda t: (-len(t["dets"]), t["rms"], -t["snr_med"]))
    kept, used = [], set()
    for tr in raw:
        dk = set(tr["sig"])
        if len(dk & used) >= 2: continue
        used |= dk; kept.append(tr)
    return kept

def find_deep_pairs(cats, all_trees_epoch, jup_ephem, v_tol=4.3, snr_min=3.5):
    cats = sorted(cats, key=lambda c: c["mjd"])
    n = len(cats)
    if n < 2: return []
    ra0, dec0, pts, moving = filter_moving_sources_tuned(cats, all_trees_epoch, stat_rad=0.90, snr_min=snr_min)
    t_mid = float(np.mean([c["mjd"] for c in cats]))
    _, _, vra_j, vdec_j, _ = jup_state(jup_ephem, t_mid)
    mov_pts = [pts[k][moving[k]] for k in range(n)]
    mov_trees = [cKDTree(p) if len(p) > 0 else None for p in mov_pts]

    pairs = []
    for i in range(n - 1):
        if len(mov_pts[i]) == 0: continue
        for j in range(i + 1, n):
            dt_hr = (cats[j]["mjd"] - cats[i]["mjd"]) * 24.0
            if dt_hr < 0.25 or len(mov_pts[j]) == 0: continue
            dx_e = vra_j * dt_hr; dy_e = vdec_j * dt_hr
            r_srch = v_tol * dt_hr + 0.5
            for ai in range(len(mov_pts[i])):
                idx_i = moving[i][ai]; mag_i = float(cats[i]["mag"][idx_i])
                nbrs_j = mov_trees[j].query_ball_point(mov_pts[i][ai] + np.array([dx_e, dy_e]), r_srch)
                for bj in nbrs_j:
                    idx_j = moving[j][bj]; mag_j = float(cats[j]["mag"][idx_j])
                    if abs(mag_j - mag_i) > 0.95: continue
                    v = (mov_pts[j][bj] - mov_pts[i][ai]) / dt_hr
                    dv = float(np.hypot(v[0] - vra_j, v[1] - vdec_j))
                    if dv > v_tol: continue
                    dets = [make_det(cats[i], idx_i), make_det(cats[j], idx_j)]
                    pairs.append({
                        "dets": dets, "vra": float(v[0]), "vdec": float(v[1]), "dv_jup": dv,
                        "mag_med": 0.5 * (mag_i + mag_j),
                        "snr_med": 0.5 * (dets[0]["snr"] + dets[1]["snr"]),
                        "span_hr": dt_hr,
                    })
    return pairs

def extend_to_adjacent_night(tr, adj_cats, all_trees_epoch, jup_ephem):
    t0 = float(np.mean([d["mjd"] for d in tr["dets"]]))
    ra0 = float(np.mean([d["ra"] for d in tr["dets"]]))
    dec0 = float(np.mean([d["dec"] for d in tr["dets"]]))
    cosd0 = np.cos(np.deg2rad(dec0))
    jra0, jdec0, jvra0, jvdec0, _ = jup_state(jup_ephem, t0)
    dvra_rel = tr["vra"] - jvra0; dvdec_rel = tr["vdec"] - jvdec0
    err_pred = min(35.0, max(10.0, 4.0 + 0.45 / max(tr["span_hr"], 0.35) * 24.0))

    cand_hits = []
    for cat in adj_cats:
        dt_day = cat["mjd"] - t0
        if not (0.4 < abs(dt_day) < 1.8): continue
        jra_t, jdec_t, _, _, _ = jup_state(jup_ephem, cat["mjd"])
        dt_hr = dt_day * 24.0
        pred_ra = ra0 + ((jra_t - jra0) * cosd0 * 3600.0 + dvra_rel * dt_hr) / (3600.0 * cosd0)
        pred_dec = dec0 + ((jdec_t - jdec0) * 3600.0 + dvdec_rel * dt_hr) / 3600.0
        if not point_in_frame(cat["meta"], pred_ra, pred_dec, pad=0.02): continue
        _, tree, tra0, tdec0 = all_trees_epoch[cat["obs_id"]]
        pxi, peta = radec_to_tan(pred_ra, pred_dec, tra0, tdec0)
        r_lo = max(0.80, 0.45 * cat["r50_star"]); r_hi = min(6.0, 2.20 * cat["r50_star"])
        for idx in tree.query_ball_point([pxi, peta], err_pred):
            if cat["snr"][idx] < 3.5 or not (r_lo <= cat["r50"][idx] <= r_hi) or cat["elong"][idx] > 3.0 or cat["near_bright"][idx]:
                continue
            if abs(float(cat["mag"][idx]) - tr["mag_med"]) > 1.2: continue
            ra_h, dec_h = float(cat["ra"][idx]), float(cat["dec"][idx])
            # Stationary check against all other frames in epoch >=12 min away
            is_st = False
            for oid2, (c2, tr2, tra2, tdec2) in all_trees_epoch.items():
                if oid2 == cat["obs_id"] or abs(c2["mjd"] - cat["mjd"]) * 1440.0 < 12.0: continue
                if not point_in_frame(c2["meta"], ra_h, dec_h, pad=0.01): continue
                xi2, eta2 = radec_to_tan(ra_h, dec_h, tra2, tdec2)
                if tr2.query([xi2, eta2])[0] < 0.90:
                    is_st = True; break
            if is_st: continue
            cand_hits.append(make_det(cat, idx))

    if not cand_hits: return None
    base_dets = tr["dets"]
    def to_jrel(d):
        jr, jd, _, _, _ = jup_state(jup_ephem, d["mjd"])
        return ((d["ra"] - jr) * cosd0 * 3600.0, (d["dec"] - jd) * 3600.0)

    best_group, best_score = None, (0, -1e9)
    for h in cand_hits:
        xh, yh = to_jrel(h)
        x0s = [to_jrel(d)[0] for d in base_dets] + [xh]
        y0s = [to_jrel(d)[1] for d in base_dets] + [yh]
        ts = np.array([d["mjd"] for d in base_dets] + [h["mjd"]])
        vrx, vry, rms0, _, px, py = fit_linear_tracklet(ts, np.array(x0s), np.array(y0s))
        if np.hypot(vrx, vry) > 4.3 or np.hypot(vrx - dvra_rel, vry - dvdec_rel) > 1.2 or rms0 > 0.65:
            continue
        by_obs = {h["obs_id"]: h}
        for h2 in cand_hits:
            if h2["obs_id"] in by_obs: continue
            dt2 = (h2["mjd"] - ts[0]) * 24.0
            xh2, yh2 = to_jrel(h2)
            if np.hypot(xh2 - (px[0] + px[1]*dt2), yh2 - (py[0] + py[1]*dt2)) < 0.75:
                by_obs[h2["obs_id"]] = h2
        adj_sel = list(by_obs.values())
        all_d = sorted(base_dets + adj_sel, key=lambda x: x["mjd"])
        xs_a = np.array([to_jrel(d)[0] for d in all_d])
        ys_a = np.array([to_jrel(d)[1] for d in all_d])
        ts_a = np.array([d["mjd"] for d in all_d])
        vx_f, vy_f, rms_lin, _, _, _ = fit_linear_tracklet(ts_a, xs_a, ys_a)
        if len(all_d) >= 4:
            dt_a = (ts_a - ts_a[0]) * 24.0
            A2 = np.column_stack([np.ones_like(dt_a), dt_a, 0.5 * dt_a**2])
            qx, _, _, _ = np.linalg.lstsq(A2, xs_a, rcond=None)
            qy, _, _, _ = np.linalg.lstsq(A2, ys_a, rcond=None)
            if np.hypot(qx[2], qy[2]) > 0.08: continue
            rms_eval = float(np.sqrt(np.mean((xs_a - A2 @ qx)**2 + (ys_a - A2 @ qy)**2)))
        else:
            rms_eval = rms_lin
        if rms_eval <= 0.42 and rms_lin <= 0.85:
            dv_match = float(np.hypot(vx_f - dvra_rel, vy_f - dvdec_rel))
            score = (len(adj_sel), -rms_eval)
            if score > best_score:
                best_score = score
                best_group = (adj_sel, rms_lin, rms_eval, vx_f, vy_f, dv_match)
    return best_group

def main():
    t0 = time.time()
    with open(f"{BASE}/frame_index.json") as f: frames = json.load(f)
    jup_ephem = load_jup_ephem()
    known_moons = load_known_moons_vel()

    # Load Gaia bright stars for 2003 saturated core masking
    gaia = np.genfromtxt(f"{PROJ}/gaia_dr3_jup2003.csv", delimiter=",", names=True)
    b11 = gaia[gaia["phot_g_mean_mag"] < 10.5]
    b13 = gaia[gaia["phot_g_mean_mag"] < 12.0]
    btree11 = cKDTree(np.column_stack([b11["ra"] * np.cos(np.deg2rad(18.0)), b11["dec"]]))
    btree13 = cKDTree(np.column_stack([b13["ra"] * np.cos(np.deg2rad(18.0)), b13["dec"]]))

    # Load previous Run 1 designations (for tagging NEW vs Run 1!)
    import csv as _csv
    run1_pts = []
    with open(f"{BASE}/summary_subaru_blind.csv") as f:
        for r in _csv.DictReader(f):
            run1_pts.append((r["desig"], r["epoch"], float(r["ra_mid"]), float(r["dec_mid"])))

    cats_by_id = {m["obs_id"]: load_and_fix_catalog(m, btree11, btree13) for m in frames}
    trees_by_epoch = defaultdict(dict)
    cats_by_ep_night = defaultdict(lambda: defaultdict(list))
    for m in frames:
        c = cats_by_id[m["obs_id"]]
        xi, eta = radec_to_tan(c["ra"], c["dec"], m["ra_center"], m["dec_center"])
        trees_by_epoch[m["epoch"]][m["obs_id"]] = (c, cKDTree(np.column_stack([xi, eta])), m["ra_center"], m["dec_center"])
        cats_by_ep_night[m["epoch"]][int(m["mjd_mid"])].append(c)

    groups = group_night_pointings(frames)

    # Layer 1: Deep triplets (n>=3 on 1 night) + auto 2-night extension
    l1_tracks = []
    for night, ci, cl in groups:
        if len(cl) < 3: continue
        ep = cl[0]["epoch"]
        cats = [cats_by_id[m["obs_id"]] for m in cl]
        trs = find_deep_triplets(cats, trees_by_epoch[ep], jup_ephem, v_tol=4.3, rms_max=0.45)
        adj_cats = cats_by_ep_night[ep].get(night - 1, []) + cats_by_ep_night[ep].get(night + 1, [])
        for tr in trs:
            tr["epoch"] = ep; tr["night"] = night; tr["layer"] = "L1_triplet"
            ext = extend_to_adjacent_night(tr, adj_cats, trees_by_epoch[ep], jup_ephem)
            if ext is not None:
                adj_sel, rms_lin, rms_eval, _, _, _ = ext
                tr["dets"] = sorted(tr["dets"] + adj_sel, key=lambda x: x["mjd"])
                tr["n_nights"] = len(set(int(d["mjd"]) for d in tr["dets"]))
                tr["rms_2n"] = rms_eval; tr["layer"] = "L1_triplet_2n"
            else:
                tr["n_nights"] = 1; tr["rms_2n"] = tr["rms"]
            l1_tracks.append(tr)

    claimed = {(d["obs_id"], d["idx"]) for tr in l1_tracks for d in tr["dets"]}

    # Layer 2 & 3: Deep 2-night pairs (n>=4 at snr>=3.5, and clean n=3 (2+1) at snr>=3.8)
    # Layer 4: Crisp high-SNR 2-visit pairs in n=2-ONLY pointings without adjacent-night Subaru coverage!
    l23_tracks = []
    l4_tracks = []
    for night, ci, cl in groups:
        if len(cl) < 2: continue
        ep = cl[0]["epoch"]
        cats = [cats_by_id[m["obs_id"]] for m in cl]
        adj_cats = cats_by_ep_night[ep].get(night - 1, []) + cats_by_ep_night[ep].get(night + 1, [])
        # Check if this pointing actually has overlapping frames on adjacent night
        ra_g = np.mean([x["ra_center"] for x in cl]); dec_g = np.mean([x["dec_center"] for x in cl])
        has_adj_ov = any(
            abs(ac["meta"]["ra_center"] - ra_g) * np.cos(np.deg2rad(dec_g)) < 0.45 and abs(ac["meta"]["dec_center"] - dec_g) < 0.45
            for ac in adj_cats
        )

        pairs = find_deep_pairs(cats, trees_by_epoch[ep], jup_ephem, v_tol=4.3, snr_min=3.5)
        for pr in pairs:
            if any((d["obs_id"], d["idx"]) in claimed for d in pr["dets"]):
                continue
            ext = extend_to_adjacent_night(pr, adj_cats, trees_by_epoch[ep], jup_ephem) if has_adj_ov else None
            if ext is not None:
                adj_sel, rms_lin, rms_eval, _, _, dv_match = ext
                all_d = sorted(pr["dets"] + adj_sel, key=lambda x: x["mjd"])
                mags = [d["mag"] for d in all_d]
                snrs = [d["snr"] for d in all_d]
                snr_med = float(np.median(snrs))
                if len(all_d) >= 4 and rms_eval <= 0.38 and dv_match <= 0.85 and np.ptp(mags) <= 1.35 and snr_med >= 3.6:
                    pr["dets"] = all_d; pr["epoch"] = ep; pr["night"] = min(int(d["mjd"]) for d in all_d)
                    pr["n_nights"] = len(set(int(d["mjd"]) for d in all_d))
                    pr["rms"] = rms_lin; pr["rms_2n"] = rms_eval; pr["snr_med"] = snr_med
                    pr["mag_med"] = float(np.median(mags)); pr["span_hr"] = float((all_d[-1]["mjd"] - all_d[0]["mjd"]) * 24.0)
                    pr["layer"] = "L2_2n_4plus"
                    l23_tracks.append(pr)
                elif len(all_d) == 3 and rms_lin <= 0.16 and dv_match <= 0.40 and np.ptp(mags) <= 0.90 and min(snrs) >= 4.0 and snr_med >= 5.5:
                    pr["dets"] = all_d; pr["epoch"] = ep; pr["night"] = min(int(d["mjd"]) for d in all_d)
                    pr["n_nights"] = len(set(int(d["mjd"]) for d in all_d))
                    pr["rms"] = rms_lin; pr["rms_2n"] = rms_lin; pr["snr_med"] = snr_med
                    pr["mag_med"] = float(np.median(mags)); pr["span_hr"] = float((all_d[-1]["mjd"] - all_d[0]["mjd"]) * 24.0)
                    pr["layer"] = "L3_2n_2plus1"
                    l23_tracks.append(pr)
            elif len(cl) == 2 and (not has_adj_ov):
                # Layer 4: High-SNR crisp 2-visit pairs in n=2-ONLY pointings without adjacent-night Subaru overlap!
                d0, d1 = pr["dets"]
                if min(d0["snr"], d1["snr"]) >= 6.5 and abs(d0["mag"] - d1["mag"]) <= 0.50:
                    if all(0.65 <= d["r50_ratio"] <= 1.55 and d["elong"] <= 2.3 for d in pr["dets"]) and pr["dv_jup"] <= 3.8:
                        pr["epoch"] = ep; pr["night"] = night; pr["n_nights"] = 1
                        pr["rms"] = 0.0; pr["rms_2n"] = 0.0
                        pr["layer"] = "L4_n2_only_pair"
                        l4_tracks.append(pr)

    # Merge & deduplicate
    layer_rank = {"L1_triplet_2n": 5, "L2_2n_4plus": 4, "L1_triplet": 3, "L3_2n_2plus1": 2, "L4_n2_only_pair": 1}
    all_cands = l1_tracks + l23_tracks + l4_tracks
    all_cands.sort(key=lambda t: (-layer_rank[t["layer"]], -len(t["dets"]), t["rms_2n"], -t["snr_med"]))
    final = []
    used = set()
    for tr in all_cands:
        dk = {(d["obs_id"], d["idx"]) for d in tr["dets"]}
        if len(dk & used) >= (2 if len(dk) >= 3 else 1):
            continue
        used |= dk
        d_m = tr["dets"][len(tr["dets"]) // 2]
        mjd_m = d_m["mjd"]
        jra, jdec, jvra, jvdec, jdel = jup_state(jup_ephem, mjd_m)
        ts = np.array([d["mjd"] for d in tr["dets"]])
        xis, etas = radec_to_tan(np.array([d["ra"] for d in tr["dets"]]), np.array([d["dec"] for d in tr["dets"]]), d_m["ra"], d_m["dec"])
        vx, vy, _, _, _, _ = fit_linear_tracklet(ts, xis, etas)
        dv_j = float(np.hypot(vx - jvra, vy - jvdec))
        sep_j = float(np.hypot((d_m["ra"] - jra) * np.cos(np.deg2rad(d_m["dec"])), d_m["dec"] - jdec))
        bound_ok = is_bound_possible(d_m["ra"], d_m["dec"], vx, vy, mjd_m, jup_ephem)
        kname, kcid, kd, kdv = match_known_moon_smart(mjd_m, d_m["ra"], d_m["dec"], vx, vy, known_moons)
        # Skip unbound objects in L3/L4 (saves vetting noise!)
        if kname is None and not bound_ok and tr["layer"] in ("L3_2n_2plus1", "L4_n2_only_pair"):
            continue
        # Match against Run 1 discoveries (tight 30" match to ANY det of Run 1!)
        r1_match = None
        for des, ep1, ra1, dec1 in run1_pts:
            if ep1 == tr["epoch"]:
                if any(np.hypot((d["ra"] - ra1) * np.cos(np.deg2rad(d["dec"])), d["dec"] - dec1) < 0.015 for d in tr["dets"]):
                    r1_match = des; break
        tr["id"] = f"R2_{tr['epoch'].replace('_','')}_{len(final)+1:03d}"
        tr["mjd_mid"] = mjd_m; tr["ra_mid"] = d_m["ra"]; tr["dec_mid"] = d_m["dec"]
        tr["vra"] = vx; tr["vdec"] = vy; tr["dv_jup"] = dv_j; tr["sep_jup_deg"] = sep_j
        tr["bound_ok"] = bool(bound_ok)
        tr["known_moon"] = kname; tr["known_sep"] = None if kname is None else round(kd, 1)
        tr["run1_match"] = r1_match
        tr.pop("sig", None)
        final.append(tr)

    out_p = f"{BASE}/run2_tracklets.json"
    with open(out_p, "w") as f:
        json.dump(final, f, indent=1)

    print(f"=== RUN 2 HIGH-RECALL RESULTS: {len(final)} total candidates in {time.time()-t0:.1f}s ===")
    for ep in ("2002_Jan", "2003_Feb", "2003_Mar"):
        sub = [t for t in final if t["epoch"] == ep]
        kn = [t for t in sub if t["known_moon"]]
        unk = [t for t in sub if not t["known_moon"] and t["bound_ok"]]
        new_u = [t for t in unk if not t["run1_match"]]
        by_l = defaultdict(int)
        for t in new_u: by_l[t["layer"]] += 1
        print(f"  {ep:8s}: known={len(kn):2d} | bound_unknown={len(unk):3d} (Run1={len(unk)-len(new_u):2d}, NEW={len(new_u):3d} -> {dict(by_l)})")

    print("\n--- Known Moons Recovered Blindly in Run 2 ---")
    for t in sorted([x for x in final if x["known_moon"]], key=lambda x: (x["epoch"], x["known_moon"])):
        print(f"  {t['epoch']:8s} {t['known_moon']:16s} sep={t['known_sep']:5.1f}\" n={len(t['dets'])}({t['n_nights']}n) R={t['mag_med']:5.2f} snr={t['snr_med']:5.1f} rms={t['rms_2n']:.3f}\" {t['layer']}")

    print("\n--- Run 1 Recoveries Confirmed in Run 2 ---")
    for t in [x for x in final if x["run1_match"]]:
        print(f"  {t['run1_match']:8s} -> {t['id']} n={len(t['dets'])}({t['n_nights']}n) R={t['mag_med']:5.2f} snr={t['snr_med']:5.1f} rms={t['rms_2n']:.3f}\" known={t['known_moon']} {t['layer']}")

    print("\n--- NEW Bound Unknown Candidates (NOT in Run 1!) ---")
    new_all = [x for x in final if not x["known_moon"] and x["bound_ok"] and not x["run1_match"]]
    for t in sorted(new_all, key=lambda x: (-layer_rank[x["layer"]], -len(x["dets"]), x["rms_2n"], -x["snr_med"]))[:60]:
        print(f"  {t['id']:16s} {t['epoch']:8s} {t['layer']:16s} n={len(t['dets'])}({t['n_nights']}n) R={t['mag_med']:5.2f} snr={t['snr_med']:5.1f} rms={t['rms_2n']:.3f}\" sepJ={t['sep_jup_deg']:.2f}d dv={t['dv_jup']:.2f} ({t['ra_mid']:.4f},{t['dec_mid']:+.4f})")

if __name__ == "__main__":
    main()
