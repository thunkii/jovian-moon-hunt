import os, json, time, warnings
import numpy as np
from datetime import datetime
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from astropy.io import fits
import triplet_finder as tf

warnings.filterwarnings("ignore")
PROJ = tf.PROJ

def load_jupiter_ephem():
    mjd0 = datetime(1858, 11, 17)
    mjds, ras, decs, vras, vdecs, deltas = [], [], [], [], [], []
    in_soe = False
    with open(f"{PROJ}/jup_ephem_2003.txt") as f:
        for l in f:
            if "$$SOE" in l: in_soe = True; continue
            if "$$EOE" in l: break
            if not in_soe: continue
            p = [x.strip() for x in l.split(",")]
            if len(p) < 8: continue
            dt = datetime.strptime(p[0], "%Y-%b-%d %H:%M")
            mjds.append((dt - mjd0).total_seconds() / 86400.0)
            ras.append(float(p[3]))
            decs.append(float(p[4]))
            vras.append(float(p[5]))   # dRA*cosDec in arcsec/hr
            vdecs.append(float(p[6]))  # dDec in arcsec/hr
            deltas.append(float(p[7]))
    return {
        "mjd": np.array(mjds), "ra": np.array(ras), "dec": np.array(decs),
        "vra": np.array(vras), "vdec": np.array(vdecs), "delta": np.array(deltas),
    }

def load_known_moons():
    with open(f"{PROJ}/known_jup_moons_2003.json") as f:
        raw = json.load(f)
    for cid, m in raw.items():
        m["sp_ra"] = CubicSpline(m["mjd"], m["ra"])
        m["sp_dec"] = CubicSpline(m["mjd"], m["dec"])
    return raw

def match_known_moon(mjd, ra, dec, known_moons, tol_arcsec=12.0):
    best_name, best_cid, best_d = None, None, 1e9
    cosd = np.cos(np.deg2rad(dec))
    for cid, m in known_moons.items():
        rm = float(m["sp_ra"](mjd))
        dm = float(m["sp_dec"](mjd))
        d = np.hypot((ra - rm) * cosd, dec - dm) * 3600.0
        if d < best_d:
            best_d = d
            best_name = m["name"]
            best_cid = cid
    if best_d <= tol_arcsec:
        return best_name, best_cid, float(best_d)
    return None, None, float(best_d)

def find_tracklets_in_triplet(cats, jup, known_moons, v_tol_arcsec_hr=3.2, rms_max=0.45, fits_paths=None):
    """
    Given 3 calibrated exposure catalogs [cat0, cat1, cat2] sorted by time,
    remove stationary sources and find all 3-detection linear tracklets moving
    within v_tol_arcsec_hr of Jupiter's velocity.
    """
    cats = sorted(cats, key=lambda c: c["mjd"])
    t = np.array([c["mjd"] for c in cats])
    dt10_hr = (t[1] - t[0]) * 24.0
    dt20_hr = (t[2] - t[0]) * 24.0
    dt21_hr = (t[2] - t[1]) * 24.0
    t_mid = np.mean(t)
    
    # Jupiter's exact velocity at t_mid (arcsec/hr)
    vra_j = float(np.interp(t_mid, jup["mjd"], jup["vra"]))
    vdec_j = float(np.interp(t_mid, jup["mjd"], jup["vdec"]))
    v_j_mag = np.hypot(vra_j, vdec_j)
    
    # Project all 3 catalogs into a common tangent plane around field center
    ra0 = float(np.median(cats[0]["ra"]))
    dec0 = float(np.median(cats[0]["dec"]))
    pts = []
    for c in cats:
        xi, eta = tf.radec_to_tan(c["ra"], c["dec"], ra0, dec0)
        pts.append(np.column_stack([xi, eta]))
    
    # Adaptive stationary-source rejection radius (never reject real moons moving near stationary point!)
    min_step = v_j_mag * min(dt10_hr, dt21_hr)
    stat_rad = min(0.85, max(0.35, 0.35 * min_step))
    
    trees = [cKDTree(p) for p in pts]
    moving_idx = []
    for k in range(3):
        is_stat = np.zeros(len(pts[k]), dtype=bool)
        for j in range(3):
            if j == k: continue
            d, _ = trees[j].query(pts[k])
            is_stat |= (d < stat_rad)
        moving_idx.append(np.where(~is_stat)[0])
    
    # Search pairs (i0, i1) consistent with Jupiter's velocity +/- v_tol_arcsec_hr
    p0 = pts[0][moving_idx[0]]
    p1 = pts[1][moving_idx[1]]
    p2 = pts[2][moving_idx[2]]
    if len(p0) == 0 or len(p1) == 0 or len(p2) == 0:
        return []
    
    tree1 = cKDTree(p1)
    tree2 = cKDTree(p2)
    
    # Expected displacement from t0 to t1
    dx_exp_10 = vra_j * dt10_hr
    dy_exp_10 = vdec_j * dt10_hr
    r_search_10 = v_tol_arcsec_hr * dt10_hr + 0.6
    
    raw_cands = []
    for a_idx in range(len(p0)):
        pred1 = p0[a_idx] + np.array([dx_exp_10, dy_exp_10])
        nbrs1 = tree1.query_ball_point(pred1, r_search_10)
        if not nbrs1: continue
        i0 = moving_idx[0][a_idx]
        m0 = cats[0]["mag"][i0]
        for b_idx in nbrs1:
            i1 = moving_idx[1][b_idx]
            m1 = cats[1]["mag"][i1]
            if abs(m1 - m0) > 1.1:
                continue
            v_est = (p1[b_idx] - p0[a_idx]) / dt10_hr
            if np.hypot(v_est[0] - vra_j, v_est[1] - vdec_j) > v_tol_arcsec_hr:
                continue
            pred2 = p0[a_idx] + v_est * dt20_hr
            nbrs2 = tree2.query_ball_point(pred2, 1.2)
            for c_idx in nbrs2:
                i2 = moving_idx[2][c_idx]
                m2 = cats[2]["mag"][i2]
                if max(m0, m1, m2) - min(m0, m1, m2) > 1.1:
                    continue
                # Linear fit to the 3 positions vs time (hours relative to t_mid)
                th = (t - t_mid) * 24.0
                xs = np.array([p0[a_idx, 0], p1[b_idx, 0], p2[c_idx, 0]])
                ys = np.array([p0[a_idx, 1], p1[b_idx, 1], p2[c_idx, 1]])
                A = np.column_stack([np.ones(3), th])
                cx, _, _, _ = np.linalg.lstsq(A, xs, rcond=None)
                cy, _, _, _ = np.linalg.lstsq(A, ys, rcond=None)
                res_x = xs - A @ cx
                res_y = ys - A @ cy
                rms = float(np.sqrt(np.mean(res_x**2 + res_y**2)))
                if rms > rms_max:
                    continue
                vx, vy = float(cx[1]), float(cy[1])
                dv_jup = float(np.hypot(vx - vra_j, vy - vdec_j))
                if dv_jup > v_tol_arcsec_hr:
                    continue
                
                # Check PSF/SNR quality across all 3 detections
                snrs = [float(cats[0]["snr"][i0]), float(cats[1]["snr"][i1]), float(cats[2]["snr"][i2])]
                mags = [float(m0), float(m1), float(m2)]
                fwhms = [float(cats[0]["fwhm"][i0]), float(cats[1]["fwhm"][i1]), float(cats[2]["fwhm"][i2])]
                elongs = [float(cats[0]["elong"][i0]), float(cats[1]["elong"][i1]), float(cats[2]["elong"][i2])]
                
                # Require decent combined SNR and PSF-like morphology (down to SNR ~ 2.5 -> Rc ~ 24.4!)
                if np.median(snrs) < 3.0 or min(snrs) < 2.5 or max(elongs) > 2.9:
                    continue
                
                ra_mid, dec_mid = tf.tan_to_radec(cx[0], cy[0], ra0, dec0)
                kname, kcid, kdist = match_known_moon(t_mid, float(ra_mid), float(dec_mid), known_moons)
                
                raw_cands.append({
                    "field": cats[0]["object"],
                    "mjd_mid": float(t_mid),
                    "ra_mid": float(ra_mid),
                    "dec_mid": float(dec_mid),
                    "vra": vx,
                    "vdec": vy,
                    "dv_jup": dv_jup,
                    "rms": rms,
                    "mag_med": float(np.median(mags)),
                    "snr_med": float(np.median(snrs)),
                    "fwhm_med": float(np.median(fwhms)),
                    "known_moon": kname,
                    "known_cid": kcid,
                    "known_dist_arcsec": kdist if kname else None,
                    "dets": [
                        {
                            "expnum": cats[k]["expnum"],
                            "mjd": float(cats[k]["mjd"]),
                            "ra": float(cats[k]["ra"][idx]),
                            "dec": float(cats[k]["dec"][idx]),
                            "mag": float(cats[k]["mag"][idx]),
                            "mag_err": float(cats[k]["mag_err"][idx]),
                            "snr": float(cats[k]["snr"][idx]),
                            "ext": int(cats[k]["ext"][idx]),
                            "x": float(cats[k]["x"][idx]),
                            "y": float(cats[k]["y"][idx]),
                        }
                        for k, idx in enumerate([i0, i1, i2])
                    ],
                })
    
    # Deduplicate overlapping tracklets sharing any detection (keep lowest RMS / highest SNR)
    raw_cands.sort(key=lambda c: (c["rms"] - 0.02 * min(c["snr_med"], 20.0)))
    used = [set(), set(), set()]
    final_cands = []
    for c in raw_cands:
        keys = [(c["dets"][k]["ext"], round(c["dets"][k]["x"], 1), round(c["dets"][k]["y"], 1)) for k in range(3)]
        if any(keys[k] in used[k] for k in range(3)):
            continue
        for k in range(3):
            used[k].add(keys[k])
        final_cands.append(c)
    return final_cands

if __name__ == "__main__":
    gaia = tf.load_gaia_catalog(2003.15)
    jup = load_jupiter_ephem()
    known = load_known_moons()
    
    paths = [f"{PROJ}/tmp/691381p.fits.fz", f"{PROJ}/tmp/691385p.fits.fz", f"{PROJ}/tmp/691391p.fits.fz"]
    cats = []
    for p in paths:
        t0 = time.time()
        c = tf.extract_exposure(p, gaia, max_workers=8)
        print(f"Extracted {os.path.basename(p)} in {time.time()-t0:.2f}s: {len(c['ra'])} src, wcs_rms={c['med_wcs_rms']:.4f}\", lim={c['med_lim_mag']:.2f}")
        cats.append(c)
    
    cands = find_tracklets_in_triplet(cats, jup, known, v_tol_arcsec_hr=3.2)
    n_known = sum(1 for c in cands if c["known_moon"])
    n_unk = len(cands) - n_known
    print(f"\nFound {len(cands)} Jovian-rate tracklets in Sheppard 0224_1: {n_known} KNOWN moons, {n_unk} UNKNOWN candidates!")
    for c in sorted(cands, key=lambda x: (x["known_moon"] is None, x["mag_med"])):
        tag = f"KNOWN:{c['known_moon']} ({c['known_dist_arcsec']:.2f}\")" if c["known_moon"] else "UNKNOWN"
        print(f"  {tag:28s} RA={c['ra_mid']:9.5f} Dec={c['dec_mid']:+8.5f} R={c['mag_med']:5.2f} SNR={c['snr_med']:5.1f} dv={c['dv_jup']:.2f}\"/h rms={c['rms']:.3f}\" fwhm={c['fwhm_med']:.2f}\"")
