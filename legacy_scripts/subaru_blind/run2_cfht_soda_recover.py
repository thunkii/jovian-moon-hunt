import os, sys, glob, json, time, socket, warnings
import numpy as np
import sep
from scipy.ndimage import map_coordinates, convolve, binary_dilation
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
SCRATCH = "/Users/maia/.gemini/antigravity/brain/6f2d6324-f61a-43e3-87a4-bffabd104c8c/scratch"
sys.path.insert(0, PROJ)
sys.path.insert(0, BASE)

import triplet_finder as tf
import soda_recover as sr
import soda_stack_recover as ssr
from step4_link_subaru_cfht import JupDynamics0103, radec_to_tan, is_physically_valid_orbit
from step5d_feb24_curved_soda_stack import build_bound_fan
from step4b_vet_skybot_and_stamps import query_skybot
from run2_vet_stamps_and_skybot import write_png

def fetch_and_search_cfht_triplet(pids, fan_pts, mag_ref, gaia, locus_tol_arcsec=26.0, max_rad_arc=210.0):
    """
    Download (or load cached) calibrated CFHT SODA cutouts covering the curved N-body fan,
    build dilated static-star masks, shift-and-stack at fan velocity, require strict blank sky
    (other_med < 1.5 sig), independent centroids, and return both candidates & calibrated frames
    for visual stamp rendering.
    """
    ras_f = np.array([p[0] for p in fan_pts])
    decs_f = np.array([p[1] for p in fan_pts])
    ra_c = float(0.5 * (np.min(ras_f) + np.max(ras_f)))
    dec_c = float(0.5 * (np.min(decs_f) + np.max(decs_f)))
    vra_m = float(np.median([p[2] for p in fan_pts]))
    vdec_m = float(np.median([p[3] for p in fan_pts]))
    cosd = np.cos(np.deg2rad(dec_c))
    half_span_arc = float(max(
        0.5 * (np.max(ras_f) - np.min(ras_f)) * cosd * 3600.0,
        0.5 * (np.max(decs_f) - np.min(decs_f)) * 3600.0
    ))
    rad_arc = min(max_rad_arc, max(65.0, half_span_arc + locus_tol_arcsec + 22.0))
    rad_deg = rad_arc / 3600.0

    frames = []
    for pid in pids[:3]:
        fp = sr.fetch_soda_cutout(pid, ra_c, dec_c, radius_deg=rad_deg)
        if fp is None:
            continue
        c = ssr._calibrate_cutout_hdu(fp, ra_c, dec_c, gaia)
        if c is not None:
            frames.append(c)
    if len(frames) < 2:
        return [], []

    frames.sort(key=lambda c: c["mjd"])
    mjd_mid = float(np.mean([c["mjd"] for c in frames]))
    scale = 0.187
    half_g = int(np.ceil((rad_arc - 8.0) / scale))
    grid_1d = np.arange(-half_g, half_g + 1) * scale
    xi_g, eta_g = np.meshgrid(grid_1d, grid_1d)
    ng = xi_g.shape[0]
    xi_f, eta_f = radec_to_tan(ras_f, decs_f, ra_c, dec_c)

    static_imgs = []
    for c in frames:
        ra_st, dec_st = tf.tan_to_radec(xi_g - c["ox"], eta_g - c["oy"], ra_c, dec_c)
        px_st, py_st = c["w"].all_world2pix(ra_st, dec_st, 0)
        im_st = map_coordinates(c["sub"], [py_st, px_st], order=1, mode="constant", cval=np.nan)
        static_imgs.append(im_st / c["rms"])

    st_stack = np.nanmedian(np.stack(static_imgs, axis=0), axis=0)
    struct5 = np.hypot(*np.mgrid[-5:6, -5:6]) <= 5.0
    struct10 = np.hypot(*np.mgrid[-10:11, -10:11]) <= 10.0
    star_bad = binary_dilation(np.nan_to_num(st_stack, nan=0.0) > 2.2, structure=struct5)
    star_bad |= binary_dilation(np.nan_to_num(st_stack, nan=0.0) > 8.0, structure=struct10)

    clean_shifts = []
    for k, c in enumerate(frames):
        dt_h = (c["mjd"] - mjd_mid) * 24.0
        sub_k = np.where(star_bad, np.nan, static_imgs[k])
        ix_m = (xi_g + vra_m * dt_h) / scale + half_g
        iy_m = (eta_g + vdec_m * dt_h) / scale + half_g
        sh_k = map_coordinates(np.nan_to_num(sub_k, nan=0.0), [iy_m, ix_m], order=1, mode="constant", cval=np.nan)
        bm_k = map_coordinates(star_bad.astype(np.float32), [iy_m, ix_m], order=0, mode="constant", cval=1.0) > 0.5
        sh_k = np.where(bm_k, np.nan, sh_k)
        clean_shifts.append(sh_k)

    cube = np.stack(clean_shifts, axis=0)
    n_val = np.sum(np.isfinite(cube), axis=0)
    c_cap = np.clip(cube, -4.0, 12.0)
    c_sorted = np.sort(np.where(np.isfinite(c_cap), c_cap, -99.0), axis=0)
    second_hi = c_sorted[-2] if len(frames) >= 2 else c_sorted[-1]
    stack = np.where((n_val >= 2) & (second_hi > 0.4), np.nanmean(c_cap, axis=0), 0.0)

    kern = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]], dtype=np.float64)
    kern /= np.sqrt(np.sum(kern**2))
    conv = convolve(np.nan_to_num(stack, nan=0.0), kern)
    nz = conv[conv != 0]
    if len(nz) < 100: return [], []
    conv_mad = float(1.4826 * np.median(np.abs(nz - np.median(nz))))
    if conv_mad <= 0: return [], []
    snr_map = conv / conv_mad

    dmin2 = np.full(xi_g.shape, 1e12, dtype=np.float32)
    for xf, yf in zip(xi_f, eta_f):
        dmin2 = np.minimum(dmin2, (xi_g - xf)**2 + (eta_g - yf)**2)
    locus_mask = dmin2 <= (locus_tol_arcsec**2)

    objs = sep.extract(np.ascontiguousarray(np.where(locus_mask, snr_map, 0.0), dtype=np.float32), 4.2, minarea=3)
    if len(objs) == 0: return [], []

    cands = []
    for o in objs:
        xi_c = (float(o["x"]) - half_g) * scale
        eta_c = (float(o["y"]) - half_g) * scale
        peak_snr = float(o["peak"])
        det_list = []
        n_clean_pos = 0
        n_indep = 0
        stamps_vis = []
        for k, c in enumerate(frames):
            dt_h = (c["mjd"] - mjd_mid) * 24.0
            xi_k = xi_c + vra_m * dt_h
            eta_k = eta_c + vdec_m * dt_h
            ix_s = int(round(xi_k / scale + half_g))
            iy_s = int(round(eta_k / scale + half_g))
            if not (16 <= ix_s < ng - 16 and 16 <= iy_s < ng - 16):
                continue
            other_imgs = [static_imgs[j][iy_s-15:iy_s+16, ix_s-15:ix_s+16] for j in range(len(frames)) if j != k]
            other_med = float(np.nanmedian([np.nanmean(v[13:18, 13:18]) for v in other_imgs]))
            if other_med > 1.5:
                continue
            ra_k, dec_k = tf.tan_to_radec(xi_k, eta_k, ra_c, dec_c)
            ra_raw, dec_raw = tf.tan_to_radec(xi_k - c["ox"], eta_k - c["oy"], ra_c, dec_c)
            px_k, py_k = c["w"].all_world2pix(ra_raw, dec_raw, 0)
            lx, ly = float(px_k), float(py_k)
            ny_s, nx_s = c["sub"].shape
            if not (8 <= lx <= nx_s - 9 and 8 <= ly <= ny_s - 9):
                continue
            fl, fle, _ = sep.sum_circle(c["sub"], np.array([lx]), np.array([ly]), 2.6, err=c["rms"], gain=1.6)
            fval = float(fl[0]); fsnr = float(fl[0] / max(fle[0], 1e-6))
            indep = False
            if fsnr >= 2.0:
                xw, yw, wf = sep.winpos(c["sub"], np.array([lx]), np.array([ly]), 1.4)
                if wf[0] == 0 and np.hypot(xw[0] - lx, yw[0] - ly) < 2.2:
                    r_w, d_w = c["w"].all_pix2world(xw[0], yw[0], 0)
                    xi_w, eta_w = radec_to_tan(float(r_w), float(d_w), ra_c, dec_c)
                    ra_k, dec_k = tf.tan_to_radec(xi_w + c["ox"], eta_w + c["oy"], ra_c, dec_c)
                    indep = True
                    n_indep += 1
            if fsnr >= 2.0:
                n_clean_pos += 1
            if fsnr >= 1.3:
                mag_k = float(-2.5 * np.log10(max(fval, 1.0)) + c["zp"]) if fval > 0 else np.nan
                det_list.append({
                    "expnum": c["expnum"], "stn": "T14", "mjd": c["mjd"],
                    "ra": float(ra_k), "dec": float(dec_k),
                    "mag": round(mag_k, 2) if np.isfinite(mag_k) else None,
                    "snr": round(fsnr, 1), "indep": indep,
                    "other_sky_sig": round(other_med, 2), "stack_snr": round(peak_snr, 1),
                })
                det_patch = static_imgs[k][iy_s-15:iy_s+16, ix_s-15:ix_s+16].astype(np.float32)
                sky_patch = np.nanmedian(np.stack(other_imgs, axis=0), axis=0).astype(np.float32)
                stamps_vis.append((det_patch, sky_patch))

        if len(det_list) >= 2 and n_clean_pos >= 2 and n_indep >= 2:
            mags = [d["mag"] for d in det_list if d["mag"] is not None]
            if len(mags) >= 2 and np.ptp(mags) <= 1.15 and abs(float(np.median(mags)) - mag_ref) <= 1.05:
                ts = np.array([d["mjd"] for d in det_list])
                xis, etas = radec_to_tan(np.array([d["ra"] for d in det_list]), np.array([d["dec"] for d in det_list]), ra_c, dec_c)
                dt_h = (ts - ts[0]) * 24.0
                if len(det_list) >= 3:
                    A = np.column_stack([np.ones_like(dt_h), dt_h])
                    px, _, _, _ = np.linalg.lstsq(A, xis, rcond=None)
                    py, _, _, _ = np.linalg.lstsq(A, etas, rcond=None)
                    rms_cf = float(np.sqrt(np.mean((xis - A @ px)**2 + (etas - A @ py)**2)))
                    vx_cf, vy_cf = float(px[1]), float(py[1])
                else:
                    rms_cf = 0.0
                    vx_cf = float((xis[1] - xis[0]) / max(dt_h[1], 1e-4))
                    vy_cf = float((etas[1] - etas[0]) / max(dt_h[1], 1e-4))
                dv_cf = float(np.hypot(vx_cf - vra_m, vy_cf - vdec_m))
                if rms_cf <= 0.35 and dv_cf <= 2.8:
                    cands.append({
                        "stack_snr": round(peak_snr, 1), "n_dets": len(det_list),
                        "R_cfht": round(float(np.median(mags)), 2),
                        "snrs": [d["snr"] for d in det_list], "mags": mags,
                        "rms_cfht": round(rms_cf, 3), "dv_cfht": round(dv_cf, 2),
                        "dets": det_list, "stamps_vis": stamps_vis,
                    })
    cands.sort(key=lambda x: (-x["n_dets"], -x["stack_snr"], x["rms_cfht"]))
    return cands, frames

def main():
    socket.getaddrinfo("ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", 443)
    t0 = time.time()
    dyn = JupDynamics0103()
    gaia = tf.load_gaia_catalog(2003.15)
    frames_sub = {f["obs_id"]: f for f in json.load(open(f"{BASE}/frame_index.json"))}
    cfht_trips = json.load(open(f"{PROJ}/cfht_2003_triplets.json"))
    r2_by_id = {t["id"]: t for t in json.load(open(f"{BASE}/run2_tracklets.json"))}
    w2_by_id = {r["id"]: r for r in json.load(open(f"{BASE}/run2_wave2_vetted.json"))}
    r1_by_id = {t["id"]: t for t in json.load(open(f"{BASE}/subaru_tracklets.json"))}

    # Build upgraded 4-det R2_2003Feb_161 (adding SUPA0018535)
    t161 = dict(w2_by_id["R2_2003Feb_161"])
    t161["dets"] = list(t161["dets"])
    cat535 = np.load(f"{BASE}/catalogs/SUPA0018535.npz")
    sep = np.hypot((cat535["ra"] - 136.72576)*np.cos(np.deg2rad(17.50775)), cat535["dec"] - 17.50775)*3600
    k = int(np.argmin(sep))
    t161["dets"].append({
        "obs_id": "SUPA0018535", "mjd": frames_sub["SUPA0018535"]["mjd_mid"],
        "ra": float(cat535["ra"][k]), "dec": float(cat535["dec"][k]),
        "mag": float(cat535["mag"][k]), "snr": float(cat535["snr"][k]),
    })
    t161["dets"].sort(key=lambda x: x["mjd"])
    t161["mag_med"] = float(np.median([d["mag"] for d in t161["dets"]]))

    targets = [
        ("S03B007_5obs", r2_by_id["R2_2003Feb_007"], 22.0),
        ("R2_2003Feb_161", t161, 22.0),
        ("R2X_2003Mar_036", w2_by_id["R2X_2003Mar_036"], 30.0),
        ("R2_2003Feb_962", r2_by_id["R2_2003Feb_962"], 32.0),
        ("R2_2003Feb_964", r2_by_id["R2_2003Feb_964"], 32.0),
        ("R2_2003Feb_967", r2_by_id["R2_2003Feb_967"], 32.0),
        ("R2_2003Feb_969", w2_by_id["R2_2003Feb_969"], 32.0),
        ("S03B004", r1_by_id["SUB_2003Feb_017"], 24.0),
        ("S03B008", r1_by_id["SUB_2003Feb_1918"], 28.0),
    ]

    print(f"=== RUN 2 CURVED N-BODY CFHT SODA RECOVERY ({len(targets)} targets) ===", flush=True)
    all_hits = []
    vis_rows = []

    for label, t, tol_arc in targets:
        mag_ref = float(t.get("mag_med", t.get("R")))
        sub_obs = [{"obs_id": d["obs_id"], "stn": "T09", "mjd": d["mjd"], "ra": d["ra"], "dec": d["dec"], "mag": d["mag"]} for d in t["dets"]]
        fan0 = build_bound_fan(t, dyn, 52694.45)
        if not fan0:
            print(f"  [{label}] empty bound fan!", flush=True)
            continue
        ra_m = float(np.mean([p[0] for p in fan0])); dec_m = float(np.mean([p[1] for p in fan0]))
        cosd = np.cos(np.deg2rad(dec_m))
        # Select overlapping Feb 24-26 triplets (and Mar 12 if close to Mar 7!)
        ov = []
        for ct in cfht_trips:
            if not (52694 <= ct["day"] <= 52697): continue
            if abs(ra_m - ct["ra"]) * cosd < 0.56 and abs(dec_m - ct["dec"]) < 0.56:
                ov.append(ct)
        ov.sort(key=lambda x: (x["day"], np.hypot((x["ra"]-ra_m)*cosd, x["dec"]-dec_m)))
        print(f"\n[{label:16s} R={mag_ref:.2f} n={len(sub_obs)}] fan_center=({ra_m:.4f},{dec_m:+.4f}) -> {len(ov)} CFHT triplets: {[c['target'] for c in ov[:4]]}", flush=True)

        for ct in ov[:4]:
            fan = build_bound_fan(t, dyn, ct["mjd"])
            if not fan: continue
            cands, _ = fetch_and_search_cfht_triplet(ct["pids"], fan, mag_ref, gaia, locus_tol_arcsec=tol_arc)
            for c in cands[:4]:
                obs_2e = sub_obs + c["dets"]
                mirrors = dyn.fit_observations(obs_2e, return_both_mirrors=True, compute_cov=True, max_nfev=45)
                valid_m = [f for f in mirrors if f["rms_2d"] <= 0.28 and is_physically_valid_orbit(f["elements"], strict=True)]
                if not valid_m: continue
                bf = min(valid_m, key=lambda x: x["rms_2d"])
                el = bf["elements"]
                # SkyBoT check at CFHT epoch
                d0c = c["dets"][0]
                sb_hits = query_skybot(d0c["mjd"], d0c["ra"], d0c["dec"], radius_arcsec=30.0)
                sb = sb_hits[0] if sb_hits and sb_hits[0]["sep_arcsec"] <= 18.0 else None
                sb_str = f" [SKYBOT {sb['name']} {sb['sep_arcsec']:.1f}\"]" if sb else ""
                print(f"  [HIT n={c['n_dets']}] {label:16s} in {ct['day']} {ct['target']:18s} | st_snr={c['stack_snr']:4.1f} R_cf={c['R_cfht']:.2f} snrs={c['snrs']} dv={c['dv_cfht']:.2f} rms_cf={c['rms_cfht']:.3f}\" | ORB rms={bf['rms_2d']:.3f}\" a={el['a_km']/1e6:.2f} e={el['e']:.3f} i={el['i']:.1f}d{sb_str}", flush=True)
                if sb is None:
                    vis_rows.append((f"{label} | {ct['target']} | n={c['n_dets']} R={c['R_cfht']} rms={bf['rms_2d']:.3f}\" a={el['a_km']/1e6:.1f} i={el['i']:.1f}d", c["stamps_vis"]))
                    c_save = {k: v for k, v in c.items() if k != "stamps_vis"}
                    all_hits.append({
                        "label": label, "R_sub": mag_ref, "triplet": ct["target"], "day": ct["day"],
                        "cand": c_save, "sub_obs": sub_obs, "fit_2e": bf, "mirrors": valid_m[:2],
                    })

    if vis_rows:
        sc = 3; tile = 31 * sc; pad = 5
        H = len(vis_rows) * (tile + pad) + pad
        W = 6 * (tile + pad) + pad
        canvas = np.full((H, W, 3), 230, dtype=np.uint8)
        print("\n=== RUN 2 CFHT VISUAL STAMP ROWS (Det=red, Other-Frames Sky=blue) ===")
        for ri, (lbl, spairs) in enumerate(vis_rows):
            print(f"  Row {ri:2d}: {lbl}")
            y0 = pad + ri * (tile + pad)
            for ci, (im_d, im_r) in enumerate(spairs[:3]):
                for sub_i, (arr, col_rgb) in enumerate([(im_d, (220, 30, 30)), (im_r, (30, 60, 220))]):
                    x0 = pad + (2 * ci + sub_i) * (tile + pad)
                    if arr is None: continue
                    norm = np.clip((np.nan_to_num(arr, nan=0.0) - (-1.5)) / (6.5 - (-1.5)), 0.0, 1.0)
                    gray = ((1.0 - norm) * 255.0).astype(np.uint8)
                    up = np.repeat(np.repeat(gray[::-1], sc, axis=0), sc, axis=1)
                    canvas[y0:y0+tile, x0:x0+tile] = up[:, :, None]
                    c = 15 * sc + 1
                    canvas[y0+c, x0+c-12:x0+c-6] = col_rgb
                    canvas[y0+c, x0+c+6:x0+c+12] = col_rgb
                    canvas[y0+c-12:y0+c-6, x0+c] = col_rgb
                    canvas[y0+c+6:y0+c+12, x0+c] = col_rgb
        png_p = f"{SCRATCH}/run2_cfht_stamps.png"
        write_png(png_p, canvas)
        print(f"Saved {png_p}")

    # Convert numpy types for JSON
    def clean_j(o):
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating, np.integer)): return o.item()
        if isinstance(o, dict): return {k: clean_j(v) for k, v in o.items()}
        if isinstance(o, list): return [clean_j(x) for x in o]
        return o

    with open(f"{BASE}/run2_cfht_hits.json", "w") as f:
        json.dump(clean_j(all_hits), f, indent=1)
    print(f"\nDONE in {time.time()-t0:.1f}s! Found {len(all_hits)} clean CFHT orbit hits.", flush=True)

if __name__ == "__main__":
    main()
