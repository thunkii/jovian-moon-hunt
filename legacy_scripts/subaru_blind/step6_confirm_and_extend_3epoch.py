import os, sys, glob, json, time, socket, warnings
import numpy as np
import sep
from scipy.ndimage import map_coordinates, convolve, binary_dilation
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
sys.path.insert(0, PROJ)
sys.path.insert(0, BASE)

import triplet_finder as tf
import soda_recover as sr
import soda_stack_recover as ssr
import jup_orbit as jo
from step4_link_subaru_cfht import JupDynamics0103, radec_to_tan, is_physically_valid_orbit

def clean_soda_recover_point(pids, pred_fn, mag_ref, gaia, search_arcsec=35.0):
    """
    Fetch (or reuse cached) 3 CFHT SODA cutouts around predicted position, apply strict dilated
    static-star masking, blank-sky verification in other frames, independent per-frame centroids,
    and return ALL clean moving detections within search_arcsec!
    """
    # Estimate mid MJD from pids? Use first frame's MJD after fetching
    # First get approximate center at median of triplet — caller passes pred_fn + approx_mjd
    raise NotImplementedError

def clean_soda_recover_triplet(ct, pred_fn, mag_ref, gaia, search_arcsec=35.0):
    ra_c, dec_c = pred_fn(ct["mjd"])
    ra_c2, dec_c2 = pred_fn(ct["mjd"] + 0.5 / 24.0)
    cosd = np.cos(np.deg2rad(dec_c))
    vra_m = ((ra_c2 - ra_c + 180.0) % 360.0 - 180.0) * cosd * 7200.0
    vdec_m = (dec_c2 - dec_c) * 7200.0
    rad_arc = max(65.0, search_arcsec + 35.0)
    rad_deg = rad_arc / 3600.0

    frames = []
    for pid in ct["pids"][:3]:
        # Check cache first
        fp = None
        for cand_fp in glob.glob(f"{PROJ}/soda_tmp/{pid}_*.fits"):
            parts = os.path.basename(cand_fp)[:-5].split("_")
            if len(parts) < 3: continue
            try: rf, df = float(parts[1]), float(parts[2])
            except ValueError: continue
            if np.hypot((rf - ra_c) * cosd, df - dec_c) < 0.015:
                fp = cand_fp; break
        if fp is None:
            fp = sr.fetch_soda_cutout(pid, ra_c, dec_c, radius_deg=rad_deg)
        if fp is None:
            continue
        c = ssr._calibrate_cutout_hdu(fp, ra_c, dec_c, gaia)
        if c is not None:
            frames.append(c)
    if len(frames) < 2:
        return []

    frames.sort(key=lambda c: c["mjd"])
    mjd_mid = float(np.mean([c["mjd"] for c in frames]))
    ra_m, dec_m = pred_fn(mjd_mid)
    scale = 0.187
    half_g = int(np.ceil((search_arcsec + 20.0) / scale))
    grid_1d = np.arange(-half_g, half_g + 1) * scale
    xi_g, eta_g = np.meshgrid(grid_1d, grid_1d)
    ng = xi_g.shape[0]

    static_imgs = []
    for c in frames:
        ra_st, dec_st = tf.tan_to_radec(xi_g - c["ox"], eta_g - c["oy"], ra_m, dec_m)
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
        clean_shifts.append(np.where(bm_k, np.nan, sh_k))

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
    if len(nz) < 80: return []
    conv_mad = float(1.4826 * np.median(np.abs(nz - np.median(nz))))
    if conv_mad <= 0: return []
    snr_map = conv / conv_mad

    smask = (xi_g**2 + eta_g**2) <= (search_arcsec**2)
    objs = sep.extract(np.ascontiguousarray(np.where(smask, snr_map, 0.0), dtype=np.float32), 4.0, minarea=3)
    if len(objs) == 0: return []

    cands = []
    for o in objs:
        xi_c = (float(o["x"]) - half_g) * scale
        eta_c = (float(o["y"]) - half_g) * scale
        peak_snr = float(o["peak"])
        det_list = []
        n_pos = n_indep = 0
        for k, c in enumerate(frames):
            dt_h = (c["mjd"] - mjd_mid) * 24.0
            xi_k = xi_c + vra_m * dt_h; eta_k = eta_c + vdec_m * dt_h
            ix_s = int(round(xi_k / scale + half_g)); iy_s = int(round(eta_k / scale + half_g))
            if not (4 <= ix_s < ng - 4 and 4 <= iy_s < ng - 4): continue
            other_vals = [static_imgs[j][iy_s-2:iy_s+3, ix_s-2:ix_s+3] for j in range(len(frames)) if j != k]
            other_med = float(np.nanmedian([np.nanmean(v) for v in other_vals]))
            if other_med > 1.5: continue
            ra_k, dec_k = tf.tan_to_radec(xi_k, eta_k, ra_m, dec_m)
            ra_raw, dec_raw = tf.tan_to_radec(xi_k - c["ox"], eta_k - c["oy"], ra_m, dec_m)
            px_k, py_k = c["w"].all_world2pix(ra_raw, dec_raw, 0)
            lx, ly = float(px_k), float(py_k)
            ny_s, nx_s = c["sub"].shape
            if not (8 <= lx <= nx_s - 9 and 8 <= ly <= ny_s - 9): continue
            fl, fle, _ = sep.sum_circle(c["sub"], np.array([lx]), np.array([ly]), 2.6, err=c["rms"], gain=1.6)
            fval = float(fl[0]); fsnr = float(fl[0] / max(fle[0], 1e-6))
            indep = False
            if fsnr >= 2.0:
                n_pos += 1
                xw, yw, wf = sep.winpos(c["sub"], np.array([lx]), np.array([ly]), 1.4)
                if wf[0] == 0 and np.hypot(xw[0] - lx, yw[0] - ly) < 2.2:
                    r_w, d_w = c["w"].all_pix2world(xw[0], yw[0], 0)
                    xi_w, eta_w = radec_to_tan(float(r_w), float(d_w), ra_m, dec_m)
                    ra_k, dec_k = tf.tan_to_radec(xi_w + c["ox"], eta_w + c["oy"], ra_m, dec_m)
                    indep = True; n_indep += 1
            if fsnr >= 1.2:
                mag_k = float(-2.5 * np.log10(max(fval, 1.0)) + c["zp"]) if fval > 0 else np.nan
                det_list.append({
                    "expnum": c["expnum"], "stn": "T14", "mjd": c["mjd"],
                    "ra": float(ra_k), "dec": float(dec_k),
                    "mag": round(mag_k, 2) if np.isfinite(mag_k) else None,
                    "snr": round(fsnr, 1), "indep": indep, "stack_snr": round(peak_snr, 1),
                })
        if len(det_list) >= 2 and n_pos >= 2 and n_indep >= 2:
            mags = [d["mag"] for d in det_list if d["mag"] is not None]
            if len(mags) >= 2 and np.ptp(mags) <= 1.2 and abs(float(np.median(mags)) - mag_ref) <= 1.1:
                cands.append({
                    "stack_snr": round(peak_snr, 1), "n_dets": len(det_list),
                    "R_cfht": round(float(np.median(mags)), 2),
                    "snrs": [d["snr"] for d in det_list], "mags": mags,
                    "sep_pred": round(float(np.hypot(xi_c, eta_c)), 2),
                    "dets": det_list,
                })
    cands.sort(key=lambda x: (-x["n_dets"], -x["stack_snr"], x["sep_pred"]))
    return cands

def check_subaru_catalogs(ev, dyn, frames, mag_ref, epochs=("2003_Mar", "2002_Jan"), tol_arcsec=6.0):
    hits = []
    for fr in frames:
        if fr["epoch"] not in epochs: continue
        rp, dp, _ = dyn.predict_radec(ev, fr["mjd_mid"])
        if not any(bb[1]-0.01 <= rp <= bb[2]+0.01 and bb[3]-0.01 <= dp <= bb[4]+0.01 for bb in fr["ccd_bboxes"]):
            continue
        cat = np.load(f"{BASE}/catalogs/{fr['obs_id']}.npz")
        cosd = np.cos(np.deg2rad(dp))
        d = np.hypot((cat["ra"] - rp) * cosd, cat["dec"] - dp) * 3600.0
        bi = int(np.argmin(d))
        if d[bi] <= tol_arcsec and abs(float(cat["mag"][bi]) - mag_ref) <= 1.4 and cat["snr"][bi] >= 3.8:
            hits.append({
                "epoch": fr["epoch"], "obs_id": fr["obs_id"], "stn": "T09", "mjd": float(fr["mjd_mid"]),
                "ra": float(cat["ra"][bi]), "dec": float(cat["dec"][bi]),
                "mag": round(float(cat["mag"][bi]), 2), "snr": round(float(cat["snr"][bi]), 1),
                "sep_pred": round(float(d[bi]), 2),
            })
    return hits

def main():
    socket.getaddrinfo("ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", 443)
    t0 = time.time()
    dyn = JupDynamics0103()
    gaia = tf.load_gaia_catalog(2003.15)
    with open(f"{BASE}/clean_feb24_hits_v2.json") as f: hits_v2 = json.load(f)
    with open(f"{PROJ}/cfht_2003_triplets.json") as f: cfht_trips = json.load(f)
    with open(f"{BASE}/frame_index.json") as f: sub_frames = json.load(f)

    # Filter to n_dets == 3 hits ONLY!
    hits_n3 = [h for h in hits_v2 if h["cand"]["n_dets"] == 3]
    print(f"Extending {len(hits_n3)} strict 3/3 Feb 24-25 CFHT hits into overlapping Feb 24-26, Mar 6-7 Subaru, Mar 25-27 & Apr 25-30 CFHT, and Jan 2002 Subaru...\n", flush=True)

    # Special pre-merge for SUB_2003Feb_012 (detected in BOTH Gladman feb24ut403 and Sheppard 0224_2 at same Carme orbit!)
    final_objects = []
    for hi, h in enumerate(hits_n3):
        tid = h["id"]
        lbl = h["known"] or tid
        R_sub = h["R_sub"]
        base_obs = h["feb_obs"] + h["cand"]["dets"]
        print(f"=== [{hi+1}/{len(hits_n3)}] {tid} ({lbl}, R_sub={R_sub:.2f}) + {h['day']} {h['triplet']} (R_cf={h['cand']['R_cfht']:.2f}, rms={h['fit_2e']['rms_2d']:.3f}\", a={h['fit_2e']['elements']['a_km']/1e6:.2f}, i={h['fit_2e']['elements']['i']:.1f}d) ===", flush=True)

        best_ext = None
        for mi, fm in enumerate(h["mirrors"][:2]):
            el0 = fm["elements"]
            ev = dyn.propagate(fm["epoch_jd"], np.array(fm["y_fit"]), dyn.mjd_utc_to_jd_tdb(52673.0), dyn.mjd_utc_to_jd_tdb(52762.0))
            def pfn(mjd, ev=ev):
                rp, dp, _ = dyn.predict_radec(ev, mjd)
                return float(rp), float(dp)

            obs_cur = list(base_obs)
            fit_cur = fm
            matched_epochs = [f"2003-02-05/06 Subaru", f"{h['day']} {h['triplet']}"]

            # A) Check OTHER overlapping Feb 24-26 CFHT triplets (same night / ±2d, search_arcsec=6"!)
            for ct in cfht_trips:
                if not (52694 <= ct["day"] <= 52698) or ct["target"] == h["triplet"]: continue
                rp, dp = pfn(ct["mjd"]); c2 = np.cos(np.deg2rad(dp))
                if abs(rp - ct["ra"]) * c2 < 0.48 and abs(dp - ct["dec"]) < 0.48:
                    res = clean_soda_recover_triplet(ct, pfn, R_sub, gaia, search_arcsec=8.0)
                    if res:
                        best_r = res[0]
                        obs_try = obs_cur + best_r["dets"]
                        f_try = dyn.fit_observations(obs_try, t0_jd=fit_cur["epoch_jd"], y0_init=np.array(fit_cur["y_fit"]), compute_cov=False, max_nfev=40)
                        if f_try and f_try["rms_2d"] <= 0.25 and is_physically_valid_orbit(f_try["elements"], strict=True):
                            obs_cur = obs_try; fit_cur = f_try
                            ev = dyn.propagate(fit_cur["epoch_jd"], np.array(fit_cur["y_fit"]), dyn.mjd_utc_to_jd_tdb(52673.0), dyn.mjd_utc_to_jd_tdb(52762.0))
                            matched_epochs.append(f"{ct['day']} {ct['target']}")
                            print(f"  [M{mi} +SAME-EPOCH CONFIRM!!] {ct['day']} {ct['target']} n={best_r['n_dets']} R={best_r['R_cfht']:.2f} snrs={best_r['snrs']} sep={best_r['sep_pred']:.2f}\" -> rms={fit_cur['rms_2d']:.3f}\"", flush=True)

            # B) Check March 6-7 Subaru catalogs (tol=8")
            mar_hits = check_subaru_catalogs(ev, dyn, sub_frames, R_sub, epochs=("2003_Mar",), tol_arcsec=8.0)
            if mar_hits:
                print(f"  [M{mi} Mar Subaru catalog hits]: {[(x['obs_id'], x['sep_pred'], x['mag'], x['snr']) for x in mar_hits[:5]]}", flush=True)
                # Try adding March Subaru hits if they fit cleanly
                obs_try = obs_cur + mar_hits
                f_try = dyn.fit_observations(obs_try, t0_jd=fit_cur["epoch_jd"], y0_init=np.array(fit_cur["y_fit"]), compute_cov=False, max_nfev=40)
                if f_try and f_try["rms_2d"] <= 0.28 and is_physically_valid_orbit(f_try["elements"], strict=True):
                    obs_cur = obs_try; fit_cur = f_try
                    ev = dyn.propagate(fit_cur["epoch_jd"], np.array(fit_cur["y_fit"]), dyn.mjd_utc_to_jd_tdb(52673.0), dyn.mjd_utc_to_jd_tdb(52762.0))
                    matched_epochs.append(f"Mar Subaru ({len(mar_hits)})")
                    print(f"    -> MAR SUBARU CONFIRMED! rms={fit_cur['rms_2d']:.3f}\"", flush=True)

            # C) Check Mar 25-27 & Apr 25-30 CFHT triplets (search_arcsec=40" for Mar 25-27, 55" for Apr!)
            for day_lo, day_hi, srch in [(52722, 52727, 45.0), (52753, 52761, 60.0), (52790, 52796, 60.0)]:
                for ct in cfht_trips:
                    if not (day_lo <= ct["day"] <= day_hi): continue
                    rp, dp = pfn(ct["mjd"]); c2 = np.cos(np.deg2rad(dp))
                    if abs(rp - ct["ra"]) * c2 < 0.47 and abs(dp - ct["dec"]) < 0.47:
                        res = clean_soda_recover_triplet(ct, pfn, R_sub, gaia, search_arcsec=srch)
                        for rc in res[:2]:
                            obs_try = obs_cur + rc["dets"]
                            f_try = dyn.fit_observations(obs_try, t0_jd=fit_cur["epoch_jd"], y0_init=np.array(fit_cur["y_fit"]), compute_cov=False, max_nfev=45)
                            if f_try and f_try["rms_2d"] <= 0.28 and is_physically_valid_orbit(f_try["elements"], strict=True):
                                obs_cur = obs_try; fit_cur = f_try
                                ev = dyn.propagate(fit_cur["epoch_jd"], np.array(fit_cur["y_fit"]), dyn.mjd_utc_to_jd_tdb(52673.0), dyn.mjd_utc_to_jd_tdb(52796.0))
                                matched_epochs.append(f"{ct['day']} {ct['target']}")
                                eln = fit_cur["elements"]
                                print(f"  [M{mi} +EXTENDED {fit_cur['arc_days']:.1f}d!!] {ct['day']} {ct['target']} n={rc['n_dets']} R={rc['R_cfht']:.2f} snrs={rc['snrs']} sep={rc['sep_pred']:.1f}\" -> rms={fit_cur['rms_2d']:.3f}\" a={eln['a_km']/1e6:.2f} e={eln['e']:.3f} i={eln['i']:.1f}d", flush=True)
                                break

            # Final fit with full covariance
            fit_fin = dyn.fit_observations(obs_cur, t0_jd=fit_cur["epoch_jd"], y0_init=np.array(fit_cur["y_fit"]), compute_cov=True, max_nfev=50)
            if fit_fin is None: continue
            # Also check Jan 2002 Subaru if arc >= 40d!
            jan02_hits = []
            if fit_fin["arc_days"] >= 40.0:
                try:
                    ev02 = dyn.propagate(fit_fin["epoch_jd"], np.array(fit_fin["y_fit"]), dyn.mjd_utc_to_jd_tdb(52283.0), fit_fin["epoch_jd"] + 1.0, rtol=1e-9, atol=1e-11)
                    jan02_hits = check_subaru_catalogs(ev02, dyn, sub_frames, R_sub, epochs=("2002_Jan",), tol_arcsec=120.0)
                    if jan02_hits:
                        print(f"  [M{mi} Jan 2002 Subaru near-hits (<120\")]: {[(x['obs_id'], x['sep_pred'], x['mag']) for x in jan02_hits[:5]]}", flush=True)
                except Exception:
                    pass

            H_R, H_V = jo.compute_absmag_H([o["mag"] for o in obs_cur if o.get("mag")], [o["mjd"] for o in obs_cur if o.get("mag")], dyn)
            score = (len(set(int(o["mjd"]) for o in obs_cur)), len(matched_epochs), round(fit_fin["arc_days"], 1), -fit_fin["rms_2d"])
            cand_obj = {
                "id": tid, "known": h["known"], "mirror": mi,
                "matched_epochs": matched_epochs,
                "n_nights": len(set(int(o["mjd"]) for o in obs_cur)),
                "n_obs": len(obs_cur),
                "arc_days": round(fit_fin["arc_days"], 2),
                "rms_2d": round(fit_fin["rms_2d"], 4),
                "rms_ra": round(fit_fin["rms_ra"], 4),
                "rms_dec": round(fit_fin["rms_dec"], 4),
                "H_R": round(H_R, 2), "H_V": round(H_V, 2),
                "elements": fit_fin["elements"], "sigma": fit_fin["sigma"],
                "epoch_jd": fit_fin["epoch_jd"], "y_fit": fit_fin["y_fit"],
                "obs": sorted(obs_cur, key=lambda x: x["mjd"]),
                "jan02_near": jan02_hits[:5],
            }
            if best_ext is None or score > best_ext[0]:
                best_ext = (score, cand_obj)

        if best_ext:
            final_objects.append(best_ext[1])

    out_p = f"{BASE}/confirmed_subaru_cfht_orbits.json"
    with open(out_p, "w") as f:
        json.dump(final_objects, f, indent=1)
    print(f"\nDONE in {time.time()-t0:.1f}s! Saved {len(final_objects)} extended candidates to {out_p}", flush=True)

if __name__ == "__main__":
    main()
