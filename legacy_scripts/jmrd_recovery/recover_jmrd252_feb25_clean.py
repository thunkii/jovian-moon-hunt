import os, sys, glob, json, time, warnings
import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, convolve, binary_dilation
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
SCRATCH = "/Users/maia/.gemini/antigravity/brain/6f2d6324-f61a-43e3-87a4-bffabd104c8c/scratch"
sys.path.insert(0, PROJ)
sys.path.insert(0, BASE)

import jup_orbit as jo
import triplet_finder as tf
from step4_link_subaru_cfht import JupDynamics0103, radec_to_tan, is_physically_valid_orbit
from run2_vet_stamps_and_skybot import write_png
from link_remaining_4 import parse_mpc80_file
from recover_jmrd252_feb25 import build_full_2d_fan

def load_and_calibrate_clean(fp, ra_c, dec_c, gaia):
    """Load cached CFHT SODA FITS cutout, pick HDU covering (ra_c, dec_c), and lock Gaia DR3 cleanly within +/-15\"."""
    with fits.open(fp) as hdul:
        phdr = hdul[0].header
        mjd = float(phdr.get("MJD-OBS", 0.0)) + 0.5 * float(phdr.get("EXPTIME", 150.0)) / 86400.0
        expnum = str(phdr.get("EXPNUM", os.path.basename(fp).split("_")[0]))
        best_hdu = None
        for h in hdul[1:]:
            if h.data is None or h.data.ndim != 2 or h.data.size < 10000: continue
            w = WCS(h.header)
            ny, nx = h.data.shape
            px, py = w.all_world2pix([ra_c], [dec_c], 0)
            # Pick HDU closest to (ra_c, dec_c) (even if slightly near edge)
            dist = max(0.0, -px[0], px[0] - nx, -py[0], py[0] - ny)
            if best_hdu is None or dist < best_hdu[0]:
                best_hdu = (dist, h.data.astype(np.float64), h.header, w, h.name)
        if best_hdu is None: return None
        _, data, hdr, w, extname = best_hdu

    bkg = sep.Background(np.ascontiguousarray(data, dtype=np.float64), bw=64, bh=64, fw=3, fh=3)
    sub = np.ascontiguousarray(data - bkg.back(), dtype=np.float64)
    rms = float(bkg.globalrms)
    objs = sep.extract(sub, 5.0, err=rms, minarea=5)
    if len(objs) < 5: return None
    # Filter clean stars
    fl, fle, _ = sep.sum_circle(sub, objs["x"], objs["y"], 3.5, err=rms, gain=1.6)
    sel = (fl > 50 * rms) & (objs["peak"] < 45000) & (objs["a"] / np.maximum(objs["b"], 0.1) < 1.8)
    if np.sum(sel) < 5: sel = fl > 20 * rms
    ra_s, dec_s = w.all_pix2world(objs["x"][sel], objs["y"][sel], 0)
    fl_s = fl[sel]

    # Select Gaia stars in cutout region
    cosd = np.cos(np.deg2rad(dec_c))
    g_sel = (np.abs(gaia["ra"] - ra_c) * cosd < 0.12) & (np.abs(gaia["dec"] - dec_c) < 0.12) & (gaia["g"] > 14.5) & (gaia["g"] < 20.8)
    gra = gaia["ra"][g_sel]; gdec = gaia["dec"][g_sel]; gmag = gaia["g"][g_sel]
    xi_s, eta_s = radec_to_tan(ra_s, dec_s, ra_c, dec_c)
    xi_g, eta_g = radec_to_tan(gra, gdec, ra_c, dec_c)

    # Tight 2D histogram offset search within +/-15" (MegaCam WCS offsets are ~(-6", -1")!)
    dxi = (xi_g[:, None] - xi_s[None, :]).ravel()
    deta = (eta_g[:, None] - eta_s[None, :]).ravel()
    in_box = (np.abs(dxi) < 15.0) & (np.abs(deta) < 15.0)
    dxi = dxi[in_box]; deta = deta[in_box]
    if len(dxi) < 3: return None
    H, xe, ye = np.histogram2d(dxi, deta, bins=np.arange(-15.0, 15.5, 1.0))
    ix, iy = np.unravel_index(np.argmax(H), H.shape)
    ox0 = 0.5*(xe[ix]+xe[ix+1]); oy0 = 0.5*(ye[iy]+ye[iy+1])
    # Refine iteratively with 1.5" matching
    ox, oy = ox0, oy0
    gtree = cKDTree(np.column_stack([xi_g, eta_g]))
    for tol in (2.5, 1.2):
        dist, idx = gtree.query(np.column_stack([xi_s + ox, eta_s + oy]))
        m = dist < tol
        if np.sum(m) < 4: break
        ox = float(np.median(xi_g[idx[m]] - xi_s[m]))
        oy = float(np.median(eta_g[idx[m]] - eta_s[m]))
    dist, idx = gtree.query(np.column_stack([xi_s + ox, eta_s + oy]))
    m = dist < 1.2
    n_match = int(np.sum(m))
    ast_rms = float(np.sqrt(np.mean(dist[m]**2))) if n_match >= 3 else 9.9
    zps = gmag[idx[m]] + 2.5 * np.log10(np.maximum(fl_s[m], 1.0))
    zp = float(np.median(zps)) if n_match >= 3 else 30.10
    return {
        "fp": fp, "expnum": expnum, "ext": extname, "mjd": mjd,
        "sub": sub, "rms": rms, "w": w, "ox": ox, "oy": oy, "zp": zp,
        "n_gaia": n_match, "ast_rms": ast_rms,
    }

def main():
    t0 = time.time()
    dyn = JupDynamics0103()
    gaia = tf.load_gaia_catalog(2003.15)
    km03 = json.load(open(f"{PROJ}/known_jup_moons_2003.json"))
    obs252 = sorted(parse_mpc80_file(f"{PROJ}/astrometry_jmrd_t09_linked/JMRD252.txt")["JMRD252"], key=lambda x: x["mjd"])

    ra_c, dec_c = 134.15562, 17.62388
    cosd = np.cos(np.deg2rad(dec_c))
    rad_arc = 195.0

    pid_info = [
        ("691633p", "Sheppard 0225_8"),
        ("691637p", "Sheppard 0225_8"),
        ("691641p", "Sheppard 0225_8"),
        ("691642p", "Gladman feb25ut507"),
        ("691648p", "Gladman feb25ut507"),
        ("691654p", "Gladman feb25ut507"),
    ]
    frames = []
    print("=== CALIBRATING ALL 6 CACHED FEB 25 CUTOUTS WITH CLEAN GAIA DR3 LOCK ===")
    for pid, fld in pid_info:
        cands_fp = sorted(glob.glob(f"{PROJ}/soda_tmp/{pid}_134.1556_17.6239*.fits"))
        if not cands_fp:
            print(f"  [NO FILE] {pid}")
            continue
        c = load_and_calibrate_clean(cands_fp[0], ra_c, dec_c, gaia)
        if c is None:
            print(f"  [FAIL] {pid}")
            continue
        c["pid"] = pid; c["field"] = fld
        frames.append(c)
        print(f"  [OK] {pid} ({fld:18s} {c['ext']:6s}) mjd={c['mjd']:.5f} shape={c['sub'].shape} n_gaia={c['n_gaia']:2d} ast_rms={c['ast_rms']:.3f}\" off=({c['ox']:+.2f}\",{c['oy']:+.2f}\") zp={c['zp']:.2f}")

    frames.sort(key=lambda c: c["mjd"])
    mjd_mid = float(np.mean([c["mjd"] for c in frames]))
    fan_pts = build_full_2d_fan(obs252, dyn, mjd_mid)
    ras_f = np.array([p[0] for p in fan_pts]); decs_f = np.array([p[1] for p in fan_pts])
    vra_m = float(np.median([p[2] for p in fan_pts])); vdec_m = float(np.median([p[3] for p in fan_pts]))
    xi_f, eta_f = radec_to_tan(ras_f, decs_f, ra_c, dec_c)

    scale = 0.187
    half_g = int(np.ceil((rad_arc - 10.0) / scale))
    grid_1d = np.arange(-half_g, half_g + 1) * scale
    xi_g, eta_g = np.meshgrid(grid_1d, grid_1d)
    ng = xi_g.shape[0]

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

    dmin2 = np.full(xi_g.shape, 1e12, dtype=np.float32)
    for xf, yf in zip(xi_f, eta_f):
        dmin2 = np.minimum(dmin2, (xi_g - xf)**2 + (eta_g - yf)**2)
    locus_mask = dmin2 <= (45.0**2)
    # Check how much of the locus is actually covered by frames (not NaN/chip gap)!
    cov_count = np.sum(np.isfinite(np.stack(static_imgs, axis=0)), axis=0)
    print(f"\nLocus coverage: total_pix={np.sum(locus_mask)}, >=3 frames={np.sum(locus_mask & (cov_count>=3))}, 6/6 frames={np.sum(locus_mask & (cov_count==6))}")

    kern = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]], dtype=np.float64)
    kern /= np.sqrt(np.sum(kern**2))

    raw_peaks = []
    for vr_tr, vd_tr in [(vra_m, vdec_m), (vra_m - 0.5, vdec_m + 0.25), (vra_m + 0.5, vdec_m - 0.25)]:
        clean_shifts = []
        for k, c in enumerate(frames):
            dt_h = (c["mjd"] - mjd_mid) * 24.0
            sub_k = np.where(star_bad, np.nan, static_imgs[k])
            ix_m = (xi_g + vr_tr * dt_h) / scale + half_g
            iy_m = (eta_g + vd_tr * dt_h) / scale + half_g
            sh_k = map_coordinates(np.nan_to_num(sub_k, nan=0.0), [iy_m, ix_m], order=1, mode="constant", cval=np.nan)
            bm_k = map_coordinates(star_bad.astype(np.float32), [iy_m, ix_m], order=0, mode="constant", cval=1.0) > 0.5
            sh_k = np.where(bm_k, np.nan, sh_k)
            clean_shifts.append(sh_k)
        cube = np.stack(clean_shifts, axis=0)
        n_val = np.sum(np.isfinite(cube), axis=0)
        c_cap = np.clip(cube, -4.0, 14.0)
        c_sorted = np.sort(np.where(np.isfinite(c_cap), c_cap, -99.0), axis=0)
        second_hi = c_sorted[-2]
        third_hi = c_sorted[-3]
        stack = np.where((n_val >= 3) & (second_hi > 0.5) & (third_hi > 0.1), np.nanmean(c_cap, axis=0), 0.0)
        conv = convolve(np.nan_to_num(stack, nan=0.0), kern)
        nz = conv[conv != 0]
        mad = float(1.4826 * np.median(np.abs(nz - np.median(nz))))
        snr_map = conv / mad
        objs = sep.extract(np.ascontiguousarray(np.where(locus_mask, snr_map, 0.0), dtype=np.float32), 4.2, minarea=3)
        for o in objs:
            xi_c = (float(o["x"]) - half_g) * scale
            eta_c = (float(o["y"]) - half_g) * scale
            raw_peaks.append((float(o["peak"]), xi_c, eta_c, vr_tr, vd_tr))

    raw_peaks.sort(key=lambda x: -x[0])
    uniq = []
    for p in raw_peaks:
        if any(np.hypot(p[1]-u[1], p[2]-u[2]) < 3.0 for u in uniq): continue
        uniq.append(p)

    print(f"Found {len(uniq)} clean moving peaks (>=4.2-sigma, >=3 frames) inside 45\" of JMRD252 corridor!")

    vis_rows = []
    saved = []
    for pi, (pk_snr, xi_c, eta_c, vr_tr, vd_tr) in enumerate(uniq[:15]):
        det_list = []
        stamps_vis = []
        for k, c in enumerate(frames):
            dt_h = (c["mjd"] - mjd_mid) * 24.0
            xi_k = xi_c + vr_tr * dt_h
            eta_k = eta_c + vd_tr * dt_h
            ix_s = int(round(xi_k / scale + half_g))
            iy_s = int(round(eta_k / scale + half_g))
            if not (16 <= ix_s < ng - 16 and 16 <= iy_s < ng - 16):
                stamps_vis.append((None, None)); continue
            other_imgs = [static_imgs[j][iy_s-15:iy_s+16, ix_s-15:ix_s+16] for j in range(len(frames)) if j != k]
            other_med = float(np.nanmedian([np.nanmean(v[13:18, 13:18]) for v in other_imgs]))
            det_patch = static_imgs[k][iy_s-15:iy_s+16, ix_s-15:ix_s+16].astype(np.float32)
            sky_patch = np.nanmedian(np.stack(other_imgs, axis=0), axis=0).astype(np.float32)
            stamps_vis.append((det_patch, sky_patch))

            ra_k, dec_k = tf.tan_to_radec(xi_k, eta_k, ra_c, dec_c)
            ra_raw, dec_raw = tf.tan_to_radec(xi_k - c["ox"], eta_k - c["oy"], ra_c, dec_c)
            px_k, py_k = c["w"].all_world2pix(ra_raw, dec_raw, 0)
            lx, ly = float(px_k), float(py_k)
            ny_s, nx_s = c["sub"].shape
            if not (8 <= lx <= nx_s - 9 and 8 <= ly <= ny_s - 9): continue
            fl, fle, _ = sep.sum_circle(c["sub"], np.array([lx]), np.array([ly]), 2.6, err=c["rms"], gain=1.6)
            fval = float(fl[0]); fsnr = float(fl[0] / max(fle[0], 1e-6))
            indep = False
            if other_med < 1.5 and fsnr >= 1.5:
                xw, yw, wf = sep.winpos(c["sub"], np.array([lx]), np.array([ly]), 1.4)
                if wf[0] == 0 and np.hypot(xw[0] - lx, yw[0] - ly) < 2.5:
                    r_w, d_w = c["w"].all_pix2world(xw[0], yw[0], 0)
                    xi_w, eta_w = radec_to_tan(float(r_w), float(d_w), ra_c, dec_c)
                    ra_k, dec_k = tf.tan_to_radec(xi_w + c["ox"], eta_w + c["oy"], ra_c, dec_c)
                    indep = True
            mag_k = float(-2.5 * np.log10(max(fval, 1.0)) + c["zp"]) if fval > 0 else None
            if other_med < 1.5 and fsnr >= 1.5 and indep:
                det_list.append({
                    "pid": c["pid"], "field": c["field"], "stn": "T14", "mjd": c["mjd"],
                    "ra": float(ra_k), "dec": float(dec_k),
                    "mag": round(mag_k, 2) if mag_k is not None else None,
                    "snr": round(fsnr, 1), "other_sky": round(other_med, 2),
                })

        if len(det_list) < 3: continue
        mags = [d["mag"] for d in det_list if d["mag"] is not None]
        ts = np.array([d["mjd"] for d in det_list])
        xis, etas = radec_to_tan(np.array([d["ra"] for d in det_list]), np.array([d["dec"] for d in det_list]), ra_c, dec_c)
        dt_h = (ts - ts[0]) * 24.0
        A = np.column_stack([np.ones_like(dt_h), dt_h])
        px, _, _, _ = np.linalg.lstsq(A, xis, rcond=None)
        py, _, _, _ = np.linalg.lstsq(A, etas, rcond=None)
        rms_cf = float(np.sqrt(np.mean((xis - A @ px)**2 + (etas - A @ py)**2)))
        vx_cf, vy_cf = float(px[1]), float(py[1])

        d0 = det_list[0]
        kmatch = None
        for m in km03.values():
            rm = float(CubicSpline(m["mjd"], m["ra"])(d0["mjd"]))
            dm = float(CubicSpline(m["mjd"], m["dec"])(d0["mjd"]))
            sep_k = np.hypot((d0["ra"]-rm)*cosd, d0["dec"]-dm)*3600
            if sep_k < 120.0: kmatch = (m["name"], round(sep_k, 1))

        comb = sorted(obs252 + det_list, key=lambda x: x["mjd"])
        ms = dyn.fit_observations(comb, return_both_mirrors=True, compute_cov=True, max_nfev=65)
        valid_m = [f for f in ms if f["rms_2d"] <= 0.65 and is_physically_valid_orbit(f["elements"], strict=True)]
        bf = min(valid_m, key=lambda x: x["rms_2d"]) if valid_m else (min(ms, key=lambda x: x["rms_2d"]) if ms else None)

        comb_no8 = sorted(obs252[:2] + det_list, key=lambda x: x["mjd"])
        ms_no8 = dyn.fit_observations(comb_no8, return_both_mirrors=True, compute_cov=False, max_nfev=50)
        bf_no8 = min([f for f in ms_no8 if is_physically_valid_orbit(f["elements"], strict=True)], key=lambda x: x["rms_2d"], default=None)

        el_s = f"rms={bf['rms_2d']:.3f}\" a={bf['elements']['a_km']/1e6:.2f} e={bf['elements']['e']:.3f} i={bf['elements']['i']:.1f}d valid={is_physically_valid_orbit(bf['elements'], strict=True)}" if bf else "NO_FIT"
        no8_s = f"no8={bf_no8['rms_2d']:.3f}\"(a={bf_no8['elements']['a_km']/1e6:.1f},i={bf_no8['elements']['i']:.1f}d)" if bf_no8 else "no8=None"
        print(f"\n  [CAND #{pi:2d}] st_snr={pk_snr:5.1f} n_indep={len(det_list)}/6 R_med={np.median(mags):.2f} snrs={[d['snr'] for d in det_list]} rms_cf={rms_cf:.3f}\" v=({vx_cf:+.2f},{vy_cf:+.2f}) km={kmatch}")
        print(f"      ALL(5+8+25): {el_s} | {no8_s}")
        if bf and bf["rms_2d"] <= 1.0:
            ev = dyn.propagate(bf["epoch_jd"], np.array(bf["y_fit"]), dyn.mjd_utc_to_jd_tdb(52674.0), dyn.mjd_utc_to_jd_tdb(52697.0), rtol=1e-9, atol=1e-11)
            for o in comb:
                rp, dp, _ = dyn.predict_radec(ev, o["mjd"])
                dr = ((o["ra"]-rp+180)%360-180)*np.cos(np.deg2rad(o["dec"]))*3600
                dd = (o["dec"]-dp)*3600
                print(f"        res {o['stn']} {str(o.get('pid','T09/Feb8')):10s} mjd={o['mjd']:.5f} ra={o['ra']:.5f} dec={o['dec']:+.5f}: dRA={dr:+.3f}\" dDec={dd:+.3f}\" mag={o.get('mag')}")
        vis_rows.append((f"Cand#{pi} st={pk_snr:.1f} n={len(det_list)}/6 R={np.median(mags):.2f} rms_cf={rms_cf:.3f}\" {el_s}", stamps_vis))
        saved.append({"idx": pi, "st_snr": pk_snr, "R_med": float(np.median(mags)), "rms_cf": rms_cf, "vx": vx_cf, "vy": vy_cf, "dets": det_list, "fit_all": bf, "fit_no8": bf_no8, "kmatch": kmatch})

    if vis_rows:
        sc = 3; tile = 31 * sc; pad = 4
        ncols = 2 * len(frames)
        H = len(vis_rows) * (tile + pad) + pad
        W = ncols * (tile + pad) + pad
        canvas = np.full((H, W, 3), 230, dtype=np.uint8)
        print(f"\n=== CLEAN JMRD252 FEB 25 VISUAL STAMP SHEET ({len(vis_rows)} rows x 6 frames Det/Sky) ===")
        for ri, (lbl, spairs) in enumerate(vis_rows):
            print(f"  Row {ri:2d}: {lbl}")
            y0 = pad + ri * (tile + pad)
            for ci, (im_d, im_r) in enumerate(spairs[:len(frames)]):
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
        png_p = f"{SCRATCH}/jmrd252_feb25_clean_stamps.png"
        write_png(png_p, canvas)
        print("Saved", png_p)

    def clean_j(o):
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating, np.integer)): return o.item()
        if isinstance(o, dict): return {k: clean_j(v) for k, v in o.items()}
        if isinstance(o, list): return [clean_j(x) for x in o]
        return o
    with open(f"{BASE}/jmrd252_feb25_clean_results.json", "w") as f:
        json.dump(clean_j(saved), f, indent=1)
    print(f"\nDONE in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
