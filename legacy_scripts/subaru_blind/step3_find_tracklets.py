import os
import json
import time
import warnings
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

BASE_DIR = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003/subaru_blind"
PROJ_DIR = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
CAT_DIR = os.path.join(BASE_DIR, "catalogs")

def radec_to_tan(ra, dec, ra0, dec0):
    """Exact gnomonic projection to tangent-plane (xi, eta) in arcsec."""
    ra_r, dec_r = np.deg2rad(ra), np.deg2rad(dec)
    ra0_r, dec0_r = np.deg2rad(ra0), np.deg2rad(dec0)
    dra = ra_r - ra0_r
    sd, cd = np.sin(dec_r), np.cos(dec_r)
    sd0, cd0 = np.sin(dec0_r), np.cos(dec0_r)
    denom = sd0 * sd + cd0 * cd * np.cos(dra)
    xi = (cd * np.sin(dra)) / denom * 206264.806247
    eta = (cd0 * sd - sd0 * cd * np.cos(dra)) / denom * 206264.806247
    return xi, eta

def load_jup_ephem():
    with open(os.path.join(BASE_DIR, "jup_ephem_0203.json")) as f:
        raw = json.load(f)
    out = {}
    for k, v in raw.items():
        m = np.array(v["mjd"])
        out[k] = {
            "mjd": m,
            "ra": CubicSpline(m, v["ra"]),
            "dec": CubicSpline(m, v["dec"]),
            "vra": CubicSpline(m, v["vra"]),
            "vdec": CubicSpline(m, v["vdec"]),
            "delta": CubicSpline(m, v["delta"]),
        }
    return out

def jup_state(jup_ephem, mjd):
    key = "2002_Jan" if mjd < 52500 else "2003_FebMar"
    e = jup_ephem[key]
    return float(e["ra"](mjd)), float(e["dec"](mjd)), float(e["vra"](mjd)), float(e["vdec"](mjd)), float(e["delta"](mjd))

def load_known_moons():
    moons = {}
    for tag, path in [
        ("2002", os.path.join(BASE_DIR, "known_jup_moons_2002.json")),
        ("2003", os.path.join(PROJ_DIR, "known_jup_moons_2003.json")),
    ]:
        with open(path) as f:
            raw = json.load(f)
        moons[tag] = {}
        for cid, m in raw.items():
            mjds = np.array(m["mjd"])
            moons[tag][cid] = {
                "name": m["name"],
                "cid": cid,
                "mjd_min": float(mjds[0]),
                "mjd_max": float(mjds[-1]),
                "sp_ra": CubicSpline(mjds, m["ra"]),
                "sp_dec": CubicSpline(mjds, m["dec"]),
            }
    return moons

def match_known_moon(mjd, ra, dec, known_moons, tol_arcsec=15.0):
    tag = "2002" if mjd < 52500 else "2003"
    cosd = np.cos(np.deg2rad(dec))
    best_name, best_cid, best_d = None, None, 1e9
    for cid, m in known_moons[tag].items():
        if not (m["mjd_min"] <= mjd <= m["mjd_max"]):
            continue
        rm = float(m["sp_ra"](mjd))
        dm = float(m["sp_dec"](mjd))
        d = float(np.hypot((ra - rm) * cosd, dec - dm) * 3600.0)
        if d < best_d:
            best_d = d
            best_name = m["name"]
            best_cid = cid
    if best_d <= tol_arcsec:
        return best_name, best_cid, best_d
    return None, None, best_d

def load_catalog(meta):
    d = np.load(os.path.join(CAT_DIR, f"{meta['obs_id']}.npz"))
    return {
        "meta": meta,
        "obs_id": meta["obs_id"],
        "mjd": float(meta["mjd_mid"]),
        "ra": d["ra"],
        "dec": d["dec"],
        "mag": d["mag"],
        "snr": d["snr"],
        "r50": d["r50"],
        "elong": d["elong"],
        "peak": d["peak"],
        "ccd": d["ccd"],
        "x": d["x"],
        "y": d["y"],
    }

def point_in_frame(meta, ra, dec, pad=0.02):
    return (meta["ra_min"] - pad <= ra <= meta["ra_max"] + pad) and (meta["dec_min"] - pad <= dec <= meta["dec_max"] + pad)

def group_night_pointings(frames, sep_deg=0.12):
    """Group frames from the same UT night into spatial pointing clusters (independent of target_name)."""
    by_night = defaultdict(list)
    for m in frames:
        night = int(m["mjd_mid"])
        by_night[night].append(m)
    groups = []
    for night in sorted(by_night):
        f_list = sorted(by_night[night], key=lambda x: x["mjd_mid"])
        # On 2003-03-07 (MJD 52705), 03J09-13 overlap Jupiter1-6 by ~0.25-0.35 deg; use wider overlap radius
        rad = 0.40 if night == 52705 else sep_deg
        clusters = []
        for m in f_list:
            placed = False
            for cl in clusters:
                ra_c = np.mean([x["ra_center"] for x in cl])
                dec_c = np.mean([x["dec_center"] for x in cl])
                cosd = np.cos(np.deg2rad(dec_c))
                if np.hypot((m["ra_center"] - ra_c) * cosd, m["dec_center"] - dec_c) < rad:
                    cl.append(m)
                    placed = True
                    break
            if not placed:
                clusters.append([m])
        for ci, cl in enumerate(clusters):
            groups.append((night, ci, cl))
    return groups

def identify_moving_sources(cats, stat_rad_arcsec=0.80):
    """Given >=2 overlapping frame catalogs, return indices of non-stationary, PSF-clean sources per frame."""
    ra0 = float(np.median(cats[0]["ra"]))
    dec0 = float(np.median(cats[0]["dec"]))
    pts = []
    for c in cats:
        xi, eta = radec_to_tan(c["ra"], c["dec"], ra0, dec0)
        pts.append(np.column_stack([xi, eta]))
    trees = [cKDTree(p) for p in pts]
    moving = []
    n = len(cats)
    for k in range(n):
        c = cats[k]
        # Reject stationary objects present within stat_rad in ANY other frame of the group
        is_stat = np.zeros(len(c["ra"]), dtype=bool)
        for j in range(n):
            if j == k:
                continue
            # Only reject against frames separated by >= 10 minutes (so a moving moon has moved >= 2")
            if abs(cats[j]["mjd"] - c["mjd"]) * 1440.0 < 8.0:
                continue
            d, _ = trees[j].query(pts[k])
            is_stat |= (d < stat_rad_arcsec)
        # Clean PSF quality cut for moving candidates
        psf_ok = (c["snr"] >= 3.8) & (c["r50"] >= 0.90) & (c["r50"] <= 6.5) & (c["elong"] <= 3.0)
        idx = np.where((~is_stat) & psf_ok)[0]
        moving.append(idx)
    return ra0, dec0, pts, moving

def fit_linear_tracklet(times, xis, etas):
    t0 = times[0]
    dt_hr = (times - t0) * 24.0
    # Linear fit xi = a + vx*dt, eta = b + vy*dt
    A = np.column_stack([np.ones_like(dt_hr), dt_hr])
    px, _, _, _ = np.linalg.lstsq(A, xis, rcond=None)
    py, _, _, _ = np.linalg.lstsq(A, etas, rcond=None)
    rx = xis - (px[0] + px[1] * dt_hr)
    ry = etas - (py[0] + py[1] * dt_hr)
    rms = float(np.sqrt(np.mean(rx**2 + ry**2)))
    max_res = float(np.max(np.hypot(rx, ry)))
    return float(px[1]), float(py[1]), rms, max_res, px, py

def find_intranight_triplets(cats, jup_ephem, v_tol=4.2, rms_max=0.40):
    """Find all >=3-detection linear tracklets within a night's spatial group."""
    cats = sorted(cats, key=lambda c: c["mjd"])
    n = len(cats)
    if n < 3:
        return []
    ra0, dec0, pts, moving = identify_moving_sources(cats, stat_rad_arcsec=0.80)
    t_mid = float(np.mean([c["mjd"] for c in cats]))
    _, _, vra_j, vdec_j, _ = jup_state(jup_ephem, t_mid)

    # Pre-build trees of moving sources per frame
    mov_pts = [pts[k][moving[k]] for k in range(n)]
    mov_trees = [cKDTree(p) if len(p) > 0 else None for p in mov_pts]

    raw_tracks = []
    # Try every pair of anchor frames (i, j) with dt >= 10 min, then collect consistent detections in all frames
    for i in range(n - 1):
        if len(mov_pts[i]) == 0:
            continue
        for j in range(i + 1, n):
            dt_ij_hr = (cats[j]["mjd"] - cats[i]["mjd"]) * 24.0
            if dt_ij_hr < 0.15 or len(mov_pts[j]) == 0:
                continue
            dx_exp = vra_j * dt_ij_hr
            dy_exp = vdec_j * dt_ij_hr
            r_srch = v_tol * dt_ij_hr + 0.6

            for ai in range(len(mov_pts[i])):
                pred_j = mov_pts[i][ai] + np.array([dx_exp, dy_exp])
                nbrs_j = mov_trees[j].query_ball_point(pred_j, r_srch)
                if not nbrs_j:
                    continue
                idx_i = moving[i][ai]
                mag_i = float(cats[i]["mag"][idx_i])
                for bj in nbrs_j:
                    idx_j = moving[j][bj]
                    mag_j = float(cats[j]["mag"][idx_j])
                    if abs(mag_j - mag_i) > 1.1:
                        continue
                    v_ij = (mov_pts[j][bj] - mov_pts[i][ai]) / dt_ij_hr
                    if np.hypot(v_ij[0] - vra_j, v_ij[1] - vdec_j) > v_tol:
                        continue

                    # Search all OTHER frames k for a consistent 3rd+ detection
                    matched = {i: idx_i, j: idx_j}
                    for k in range(n):
                        if k == i or k == j or mov_trees[k] is None:
                            continue
                        dt_ki = (cats[k]["mjd"] - cats[i]["mjd"]) * 24.0
                        pred_k = mov_pts[i][ai] + v_ij * dt_ki
                        # Prediction tolerance scales gently with extrapolation ratio
                        tol_k = max(0.85, 0.55 + 0.35 * abs(dt_ki) / max(dt_ij_hr, 0.25))
                        tol_k = min(tol_k, 1.8)
                        nbrs_k = mov_trees[k].query_ball_point(pred_k, tol_k)
                        if not nbrs_k:
                            continue
                        best_k = None
                        best_d = 1e9
                        for ck in nbrs_k:
                            idx_k = moving[k][ck]
                            if abs(float(cats[k]["mag"][idx_k]) - 0.5 * (mag_i + mag_j)) > 1.1:
                                continue
                            d = float(np.linalg.norm(mov_pts[k][ck] - pred_k))
                            if d < best_d:
                                best_d = d
                                best_k = idx_k
                        if best_k is not None:
                            matched[k] = best_k

                    if len(matched) >= 3:
                        ks = sorted(matched.keys())
                        times = np.array([cats[k]["mjd"] for k in ks])
                        xis = np.array([pts[k][matched[k], 0] for k in ks])
                        etas = np.array([pts[k][matched[k], 1] for k in ks])
                        mags = np.array([cats[k]["mag"][matched[k]] for k in ks])
                        snrs = np.array([cats[k]["snr"][matched[k]] for k in ks])
                        vx, vy, rms, max_res, _, _ = fit_linear_tracklet(times, xis, etas)
                        dv = float(np.hypot(vx - vra_j, vy - vdec_j))
                        span_hr = float((times[-1] - times[0]) * 24.0)
                        if rms <= rms_max and max_res <= 0.65 and dv <= v_tol and span_hr >= 0.35:
                            if float(np.ptp(mags)) <= 1.25 and float(np.median(snrs)) >= 4.2:
                                sig = tuple((cats[k]["obs_id"], int(matched[k])) for k in ks)
                                raw_tracks.append({
                                    "sig": sig,
                                    "dets": [
                                        {
                                            "obs_id": cats[k]["obs_id"],
                                            "mjd": float(cats[k]["mjd"]),
                                            "ra": float(cats[k]["ra"][matched[k]]),
                                            "dec": float(cats[k]["dec"][matched[k]]),
                                            "mag": float(cats[k]["mag"][matched[k]]),
                                            "snr": float(cats[k]["snr"][matched[k]]),
                                            "r50": float(cats[k]["r50"][matched[k]]),
                                            "elong": float(cats[k]["elong"][matched[k]]),
                                            "ccd": int(cats[k]["ccd"][matched[k]]),
                                            "x": float(cats[k]["x"][matched[k]]),
                                            "y": float(cats[k]["y"][matched[k]]),
                                            "idx": int(matched[k]),
                                        }
                                        for k in ks
                                    ],
                                    "vra": vx, "vdec": vy, "dv_jup": dv,
                                    "rms": rms, "max_res": max_res,
                                    "mag_med": float(np.median(mags)),
                                    "snr_med": float(np.median(snrs)),
                                    "span_hr": span_hr,
                                })

    # Deduplicate overlapping tracks (prefer more detections, then lower RMS)
    raw_tracks.sort(key=lambda t: (-len(t["dets"]), t["rms"], -t["snr_med"]))
    kept = []
    used_dets = set()
    for tr in raw_tracks:
        det_keys = set(tr["sig"])
        if len(det_keys & used_dets) >= 2:
            continue
        used_dets |= det_keys
        kept.append(tr)
    return kept

def find_intranight_pairs(cats, jup_ephem, v_tol=4.2, snr_min=4.5):
    """Find clean 2-detection intra-night pairs (for 2-visit fields to link across adjacent nights)."""
    cats = sorted(cats, key=lambda c: c["mjd"])
    n = len(cats)
    if n < 2:
        return []
    ra0, dec0, pts, moving = identify_moving_sources(cats, stat_rad_arcsec=0.80)
    t_mid = float(np.mean([c["mjd"] for c in cats]))
    _, _, vra_j, vdec_j, _ = jup_state(jup_ephem, t_mid)
    mov_pts = [pts[k][moving[k]] for k in range(n)]
    mov_trees = [cKDTree(p) if len(p) > 0 else None for p in mov_pts]

    pairs = []
    for i in range(n - 1):
        if len(mov_pts[i]) == 0:
            continue
        for j in range(i + 1, n):
            dt_hr = (cats[j]["mjd"] - cats[i]["mjd"]) * 24.0
            if dt_hr < 0.25 or len(mov_pts[j]) == 0:
                continue
            dx_exp = vra_j * dt_hr
            dy_exp = vdec_j * dt_hr
            r_srch = v_tol * dt_hr + 0.5
            for ai in range(len(mov_pts[i])):
                idx_i = moving[i][ai]
                if cats[i]["snr"][idx_i] < snr_min:
                    continue
                pred_j = mov_pts[i][ai] + np.array([dx_exp, dy_exp])
                nbrs_j = mov_trees[j].query_ball_point(pred_j, r_srch)
                if not nbrs_j:
                    continue
                mag_i = float(cats[i]["mag"][idx_i])
                for bj in nbrs_j:
                    idx_j = moving[j][bj]
                    if cats[j]["snr"][idx_j] < snr_min:
                        continue
                    mag_j = float(cats[j]["mag"][idx_j])
                    if abs(mag_j - mag_i) > 0.9:
                        continue
                    v = (mov_pts[j][bj] - mov_pts[i][ai]) / dt_hr
                    dv = float(np.hypot(v[0] - vra_j, v[1] - vdec_j))
                    if dv > v_tol:
                        continue
                    pairs.append({
                        "dets": [
                            {
                                "obs_id": cats[k]["obs_id"],
                                "mjd": float(cats[k]["mjd"]),
                                "ra": float(cats[k]["ra"][idx_k]),
                                "dec": float(cats[k]["dec"][idx_k]),
                                "mag": float(cats[k]["mag"][idx_k]),
                                "snr": float(cats[k]["snr"][idx_k]),
                                "r50": float(cats[k]["r50"][idx_k]),
                                "elong": float(cats[k]["elong"][idx_k]),
                                "ccd": int(cats[k]["ccd"][idx_k]),
                                "x": float(cats[k]["x"][idx_k]),
                                "y": float(cats[k]["y"][idx_k]),
                                "idx": int(idx_k),
                            }
                            for k, idx_k in ((i, idx_i), (j, idx_j))
                        ],
                        "vra": float(v[0]), "vdec": float(v[1]), "dv_jup": dv,
                        "mag_med": 0.5 * (mag_i + mag_j),
                        "snr_med": 0.5 * (float(cats[i]["snr"][idx_i]) + float(cats[j]["snr"][idx_j])),
                        "span_hr": dt_hr,
                    })
    return pairs

def check_stationary_in_epoch(ra, dec, mjd, all_cats_epoch, all_trees_epoch, stat_rad=0.80):
    """Verify a candidate detection is NOT coincident with a stationary source in another frame of the same epoch (>15 min away)."""
    cosd = np.cos(np.deg2rad(dec))
    for oid, (cat, tree, ra0, dec0) in all_trees_epoch.items():
        if abs(cat["mjd"] - mjd) * 1440.0 < 15.0:
            continue
        if not point_in_frame(cat["meta"], ra, dec, pad=0.01):
            continue
        xi, eta = radec_to_tan(ra, dec, ra0, dec0)
        d, _ = tree.query([xi, eta])
        if d < stat_rad:
            return True
    return False

def extend_tracklet_to_adjacent_night(tr, adj_cats, all_trees_epoch, jup_ephem):
    """
    Propagate a 1-night tracklet (n>=3) or pair (n=2) to adjacent night (±1 day) accounting for Jupiter's
    non-linear sky acceleration (Delta_Jup(t) - Delta_Jup(t0)) + linear relative velocity!
    """
    d0 = tr["dets"][0]
    t0 = float(np.mean([d["mjd"] for d in tr["dets"]]))
    ra0 = float(np.mean([d["ra"] for d in tr["dets"]]))
    dec0 = float(np.mean([d["dec"] for d in tr["dets"]]))
    cosd0 = np.cos(np.deg2rad(dec0))
    jra0, jdec0, jvra0, jvdec0, _ = jup_state(jup_ephem, t0)

    # Relative velocity w.r.t. Jupiter (arcsec/hr) — nearly constant over 1 day!
    dvra_rel = tr["vra"] - jvra0
    dvdec_rel = tr["vdec"] - jvdec0

    # Find all detections on adjacent night near predicted position
    # Uncertainty over 24 hr: ~0.25" / span_hr * 24 hr + ~3" orbital curvature
    err_pred = min(35.0, max(10.0, 4.0 + 0.45 / max(tr["span_hr"], 0.35) * 24.0))

    cand_hits = []
    for cat in adj_cats:
        dt_day = cat["mjd"] - t0
        if not (0.4 < abs(dt_day) < 1.8):
            continue
        jra_t, jdec_t, _, _, _ = jup_state(jup_ephem, cat["mjd"])
        # Predicted RA/Dec = pos0 + Jupiter sky shift + relative velocity * dt
        dt_hr = dt_day * 24.0
        dra_j_arcsec = (jra_t - jra0) * cosd0 * 3600.0
        ddec_j_arcsec = (jdec_t - jdec0) * 3600.0
        pred_ra = ra0 + (dra_j_arcsec + dvra_rel * dt_hr) / (3600.0 * cosd0)
        pred_dec = dec0 + (ddec_j_arcsec + dvdec_rel * dt_hr) / 3600.0

        if not point_in_frame(cat["meta"], pred_ra, pred_dec, pad=0.02):
            continue

        # Query catalog
        _, tree, tra0, tdec0 = all_trees_epoch[cat["obs_id"]]
        pxi, peta = radec_to_tan(pred_ra, pred_dec, tra0, tdec0)
        nbrs = tree.query_ball_point([pxi, peta], err_pred)
        for idx in nbrs:
            if cat["snr"][idx] < 3.8 or cat["r50"][idx] < 0.85 or cat["elong"][idx] > 3.2:
                continue
            if abs(float(cat["mag"][idx]) - tr["mag_med"]) > 1.1:
                continue
            ra_h = float(cat["ra"][idx])
            dec_h = float(cat["dec"][idx])
            if check_stationary_in_epoch(ra_h, dec_h, cat["mjd"], None, all_trees_epoch, stat_rad=0.75):
                continue
            cand_hits.append({
                "obs_id": cat["obs_id"],
                "mjd": float(cat["mjd"]),
                "ra": ra_h, "dec": dec_h,
                "mag": float(cat["mag"][idx]),
                "snr": float(cat["snr"][idx]),
                "r50": float(cat["r50"][idx]),
                "elong": float(cat["elong"][idx]),
                "ccd": int(cat["ccd"][idx]),
                "x": float(cat["x"][idx]),
                "y": float(cat["y"][idx]),
                "idx": int(idx),
                "d_pred": float(np.hypot((ra_h - pred_ra) * cosd0, dec_h - pred_dec) * 3600.0),
            })

    if not cand_hits:
        return None

    # Group cand_hits by consistent 2-night Jupiter-relative linear track!
    # Transform all candidate hits to Jupiter-relative (xi_rel, eta_rel) at t0
    base_dets = tr["dets"]
    def to_jrel(d):
        jr, jd, _, _, _ = jup_state(jup_ephem, d["mjd"])
        return ((d["ra"] - jr) * cosd0 * 3600.0, (d["dec"] - jd) * 3600.0)

    # Try each cand_hit as an anchor on the adjacent night, fit a 2-night Jupiter-relative linear track,
    # and pull in any other adj-night hits on that exact same line!
    best_group = None
    best_score = (0, 1e9)  # (n_adj, rms_2n)
    for h in cand_hits:
        xh, yh = to_jrel(h)
        # Fit relative velocity from base_dets + h
        x0s = [to_jrel(d)[0] for d in base_dets] + [xh]
        y0s = [to_jrel(d)[1] for d in base_dets] + [yh]
        ts = np.array([d["mjd"] for d in base_dets] + [h["mjd"]])
        vrx, vry, rms0, maxr0, px, py = fit_linear_tracklet(ts, np.array(x0s), np.array(y0s))
        # Check relative velocity is still physical (<= 4.2 "/hr) and close to night-1 velocity
        if np.hypot(vrx, vry) > 4.2:
            continue
        if np.hypot(vrx - dvra_rel, vry - dvdec_rel) > 1.2:
            continue
        if rms0 > 0.65:
            continue
        # Pull in all other adj-night frames consistent with this 2-night line
        by_obs = {h["obs_id"]: h}
        for h2 in cand_hits:
            if h2["obs_id"] in by_obs:
                continue
            dt2 = (h2["mjd"] - ts[0]) * 24.0
            xh2, yh2 = to_jrel(h2)
            res2 = np.hypot(xh2 - (px[0] + px[1] * dt2), yh2 - (py[0] + py[1] * dt2))
            if res2 < 0.75:
                by_obs[h2["obs_id"]] = h2
        adj_sel = list(by_obs.values())
        all_d = sorted(base_dets + adj_sel, key=lambda x: x["mjd"])
        xs_all = np.array([to_jrel(d)[0] for d in all_d])
        ys_all = np.array([to_jrel(d)[1] for d in all_d])
        ts_all = np.array([d["mjd"] for d in all_d])
        # Quadratic fit in Jup-relative coords (accounts for orbital acceleration over 24h) if >=4 dets, else linear
        vx_f, vy_f, rms_lin, max_lin, _, _ = fit_linear_tracklet(ts_all, xs_all, ys_all)
        if len(all_d) >= 4:
            dt_all = (ts_all - ts_all[0]) * 24.0
            A2 = np.column_stack([np.ones_like(dt_all), dt_all, 0.5 * dt_all**2])
            qx, _, _, _ = np.linalg.lstsq(A2, xs_all, rcond=None)
            qy, _, _, _ = np.linalg.lstsq(A2, ys_all, rcond=None)
            # Acceleration bound for Jovian moon: GM_J / r^2 at r>=10e6 km -> <= 0.06 "/hr^2
            acc = float(np.hypot(qx[2], qy[2]))
            rx2 = xs_all - A2 @ qx
            ry2 = ys_all - A2 @ qy
            rms_q = float(np.sqrt(np.mean(rx2**2 + ry2**2)))
            if acc > 0.08:
                continue
            rms_eval = rms_q
        else:
            rms_eval = rms_lin

        if rms_eval <= 0.45 and rms_lin <= 0.85:
            dv_match = float(np.hypot(vx_f - dvra_rel, vy_f - dvdec_rel))
            score = (len(adj_sel), -rms_eval)
            if score > best_score:
                best_score = score
                best_group = (adj_sel, rms_lin, rms_eval, vx_f, vy_f, dv_match)

    return best_group

def main():
    t_start = time.time()
    with open(os.path.join(BASE_DIR, "frame_index.json")) as f:
        frames = json.load(f)
    print(f"Loaded {len(frames)} extracted Subaru frames from frame_index.json")

    jup_ephem = load_jup_ephem()
    known_moons = load_known_moons()

    # Load all catalogs into memory (~80 MB total, super fast!)
    cats_by_id = {}
    for m in frames:
        cats_by_id[m["obs_id"]] = load_catalog(m)

    # Pre-build per-frame tangent-plane KDTrees per epoch for fast stationary check & adjacent-night lookup
    trees_by_epoch = defaultdict(dict)
    cats_by_epoch_night = defaultdict(lambda: defaultdict(list))
    for m in frames:
        c = cats_by_id[m["obs_id"]]
        ra0, dec0 = m["ra_center"], m["dec_center"]
        xi, eta = radec_to_tan(c["ra"], c["dec"], ra0, dec0)
        trees_by_epoch[m["epoch"]][m["obs_id"]] = (c, cKDTree(np.column_stack([xi, eta])), ra0, dec0)
        cats_by_epoch_night[m["epoch"]][int(m["mjd_mid"])].append(c)

    # 1. Group frames per night by spatial overlap
    groups = group_night_pointings(frames, sep_deg=0.12)
    print(f"Formed {len(groups)} night-pointing spatial groups:")
    for night, ci, cl in groups:
        ep = cl[0]["epoch"]
        targs = sorted(set(x["target"] for x in cl))
        span = (max(x["mjd_mid"] for x in cl) - min(x["mjd_mid"] for x in cl)) * 1440.0
        print(f"  {ep:8s} MJD {night} grp={ci:2d} n={len(cl):2d} span={span:5.1f}m ra={np.mean([x['ra_center'] for x in cl]):7.3f} dec={np.mean([x['dec_center'] for x in cl]):+7.3f} {targs}")

    # 2. Layer A: Find all >=3-detection intra-night tracklets
    layerA_tracks = []
    for night, ci, cl in groups:
        if len(cl) < 3:
            continue
        cats = [cats_by_id[m["obs_id"]] for m in cl]
        trs = find_intranight_triplets(cats, jup_ephem, v_tol=4.2, rms_max=0.40)
        ep = cl[0]["epoch"]
        for tr in trs:
            tr["epoch"] = ep
            tr["night"] = night
            tr["layer"] = "A_triplet"
            # Check if extended to adjacent night
            adj_cats = []
            for dn in (-1, 1):
                adj_cats.extend(cats_by_epoch_night[ep].get(night + dn, []))
            ext = extend_tracklet_to_adjacent_night(tr, adj_cats, trees_by_epoch[ep], jup_ephem)
            if ext is not None:
                adj_sel, rms_lin, rms_eval, vx_rel, vy_rel, dv_match = ext
                tr["dets"] = sorted(tr["dets"] + adj_sel, key=lambda x: x["mjd"])
                tr["n_nights"] = len(set(int(d["mjd"]) for d in tr["dets"]))
                tr["rms_2n"] = rms_eval
                tr["layer"] = "A_triplet_2night"
            else:
                tr["n_nights"] = 1
                tr["rms_2n"] = tr["rms"]
            layerA_tracks.append(tr)

    print(f"\nLayer A (>=3 dets on 1 night, with 2-night auto-extension): {len(layerA_tracks)} tracklets")

    # Track already-claimed detections so Layer B only adds NEW 2-night linkages
    claimed_dets = set()
    for tr in layerA_tracks:
        for d in tr["dets"]:
            claimed_dets.add((d["obs_id"], d["idx"]))

    # 3. Layer B: Find 2-detection intra-night pairs in ALL n>=2 groups that confirm on the adjacent night!
    # Crucial for 2003-02-05 (n=2 per field -> Feb 6), 2003-03-06 (n=2 fields -> Mar 7), 2002-01-11 (2C/2D -> Jan 10)
    layerB_tracks = []
    for night, ci, cl in groups:
        if len(cl) < 2:
            continue
        ep = cl[0]["epoch"]
        adj_cats = []
        for dn in (-1, 1):
            adj_cats.extend(cats_by_epoch_night[ep].get(night + dn, []))
        if not adj_cats:
            continue
        cats = [cats_by_id[m["obs_id"]] for m in cl]
        pairs = find_intranight_pairs(cats, jup_ephem, v_tol=4.2, snr_min=4.5)
        for pr in pairs:
            # Skip if already part of a Layer A tracklet
            if any((d["obs_id"], d["idx"]) in claimed_dets for d in pr["dets"]):
                continue
            ext = extend_tracklet_to_adjacent_night(pr, adj_cats, trees_by_epoch[ep], jup_ephem)
            if ext is not None:
                adj_sel, rms_lin, rms_eval, vx_rel, vy_rel, dv_match = ext
                # Require strong 2-night linkage:
                # - >=4 total dets (2+2) with tight rms_eval <= 0.35" and dv_match <= 0.8 "/hr, OR
                # - 3 total dets (2+1) with very tight rms_lin <= 0.16", dv_match <= 0.45 "/hr, snr_med >= 7.5
                all_d = sorted(pr["dets"] + adj_sel, key=lambda x: x["mjd"])
                snr_med = float(np.median([d["snr"] for d in all_d]))
                if (len(all_d) >= 4 and rms_eval <= 0.35 and dv_match <= 0.85 and snr_med >= 4.5) or (len(all_d) == 3 and rms_lin <= 0.16 and dv_match <= 0.45 and snr_med >= 7.5):
                    pr["dets"] = all_d
                    pr["epoch"] = ep
                    pr["night"] = min(int(d["mjd"]) for d in all_d)
                    pr["n_nights"] = len(set(int(d["mjd"]) for d in all_d))
                    pr["rms"] = rms_lin
                    pr["rms_2n"] = rms_eval
                    pr["snr_med"] = snr_med
                    pr["mag_med"] = float(np.median([d["mag"] for d in all_d]))
                    pr["span_hr"] = float((all_d[-1]["mjd"] - all_d[0]["mjd"]) * 24.0)
                    pr["layer"] = "B_2night_pair"
                    layerB_tracks.append(pr)

    print(f"Layer B (2-night pair linkages): {len(layerB_tracks)} tracklets before dedup")

    # Merge Layer A + Layer B and deduplicate globally (by shared detections across adjacent nights)
    all_tracks = layerA_tracks + layerB_tracks
    all_tracks.sort(key=lambda t: (-t["n_nights"], -len(t["dets"]), t["rms_2n"], -t["snr_med"]))
    final_tracks = []
    global_used = set()
    for tr in all_tracks:
        dk = set((d["obs_id"], d["idx"]) for d in tr["dets"])
        if len(dk & global_used) >= 2:
            continue
        global_used |= dk
        # Compute Jupiter-relative position, angular sep, velocity, and match known moons
        d_mid = tr["dets"][len(tr["dets"]) // 2]
        mjd_m = d_mid["mjd"]
        jra, jdec, jvra, jvdec, jdel = jup_state(jup_ephem, mjd_m)
        cosd = np.cos(np.deg2rad(d_mid["dec"]))
        sep_jup_deg = float(np.hypot((d_mid["ra"] - jra) * cosd, d_mid["dec"] - jdec))
        # Recompute exact mean velocity from all dets in night 1 (or all dets)
        ts = np.array([d["mjd"] for d in tr["dets"]])
        xis, etas = radec_to_tan(
            np.array([d["ra"] for d in tr["dets"]]),
            np.array([d["dec"] for d in tr["dets"]]),
            d_mid["ra"], d_mid["dec"]
        )
        vx, vy, _, _, _, _ = fit_linear_tracklet(ts, xis, etas)
        dv_jup = float(np.hypot(vx - jvra, vy - jvdec))
        kname, kcid, kd = match_known_moon(mjd_m, d_mid["ra"], d_mid["dec"], known_moons, tol_arcsec=18.0)

        # Estimate H_R (approximate absolute mag at phase angle alpha~1-6 deg)
        # H ~ R - 5*log10(r*Delta) - beta*alpha; at opposition r~5.2, Delta~4.2 -> 5*log10(22) ~ 6.71
        dist_mod = 5.0 * np.log10(jdel * (jdel + 0.98))
        h_approx = float(tr["mag_med"] - dist_mod - 0.15)

        tr["id"] = f"SUB_{tr['epoch'].replace('_', '')}_{len(final_tracks)+1:03d}"
        tr["mjd_mid"] = mjd_m
        tr["ra_mid"] = d_mid["ra"]
        tr["dec_mid"] = d_mid["dec"]
        tr["vra"] = vx
        tr["vdec"] = vy
        tr["dv_jup"] = dv_jup
        tr["sep_jup_deg"] = sep_jup_deg
        tr["known_moon"] = kname
        tr["known_cid"] = kcid
        tr["known_sep_arcsec"] = None if kname is None else round(kd, 2)
        tr["h_approx"] = round(h_approx, 2)
        tr.pop("sig", None)
        final_tracks.append(tr)

    # Summary stats!
    out_path = os.path.join(BASE_DIR, "subaru_tracklets.json")
    with open(out_path, "w") as f:
        json.dump(final_tracks, f, indent=1)

    print(f"\n=== FINAL BLIND SUBARU TRACKLETS: {len(final_tracks)} (in {time.time()-t_start:.1f}s) ===")
    for ep in ("2002_Jan", "2003_Feb", "2003_Mar"):
        sub = [t for t in final_tracks if t["epoch"] == ep]
        kn = [t for t in sub if t["known_moon"] is not None]
        unk = [t for t in sub if t["known_moon"] is None]
        n2 = [t for t in sub if t["n_nights"] >= 2]
        n2_unk = [t for t in unk if t["n_nights"] >= 2]
        print(f"  {ep:8s}: total={len(sub):3d} | known_moons={len(kn):2d} | unknown={len(unk):3d} | 2-night total={len(n2):2d} (unknown={len(n2_unk):2d})")

    print("\n--- Known Jovian Moons Recovered Blindly (Pipeline Validation!) ---")
    for t in sorted([x for x in final_tracks if x["known_moon"]], key=lambda x: (x["epoch"], x["known_moon"])):
        print(f"  {t['id']} {t['epoch']:8s} {t['known_moon']:18s} sep={t['known_sep_arcsec']:5.2f}\" n={len(t['dets']):2d} ({t['n_nights']}n) R={t['mag_med']:5.2f} snr={t['snr_med']:6.1f} rms={t['rms_2n']:.3f}\" dv={t['dv_jup']:.2f}\"/h {t['layer']}")

    print("\n--- Top Unknown Candidates (2-night first, then highest SNR) ---")
    unks = sorted([x for x in final_tracks if x["known_moon"] is None], key=lambda x: (-x["n_nights"], -len(x["dets"]), -x["snr_med"]))
    for t in unks[:50]:
        print(f"  {t['id']} {t['epoch']:8s} n={len(t['dets']):2d} ({t['n_nights']}n) R={t['mag_med']:5.2f} H~{t['h_approx']:4.1f} snr={t['snr_med']:5.1f} rms={t['rms_2n']:.3f}\" sepJ={t['sep_jup_deg']:.2f}d dv={t['dv_jup']:.2f}\"/h v=({t['vra']:+.2f},{t['vdec']:+.2f}) {t['layer']}")

if __name__ == "__main__":
    main()
