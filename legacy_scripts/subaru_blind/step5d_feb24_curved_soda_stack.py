import os, sys, json, time, warnings
import numpy as np
import sep
from astropy.io import fits
from scipy.ndimage import map_coordinates, convolve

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

def build_bound_fan(t, dyn, target_mjd):
    """Return list of (ra, dec, vra, vdec) at target_mjd spanning all bound Jovian orbits consistent with Subaru tracklet t."""
    dA, dB = t["dets"][0], t["dets"][-1]
    roA, jtA = dyn.obs_ssb_pos(dA["mjd"]); roB, jtB = dyn.obs_ssb_pos(dB["mjd"])
    dA_nom = np.linalg.norm(dyn.sp_jup(jtA) - roA)
    dB_nom = np.linalg.norm(dyn.sp_jup(jtB) - roB)
    uA = np.array([np.cos(np.deg2rad(dA["dec"]))*np.cos(np.deg2rad(dA["ra"])), np.cos(np.deg2rad(dA["dec"]))*np.sin(np.deg2rad(dA["ra"])), np.sin(np.deg2rad(dA["dec"]))])
    uB = np.array([np.cos(np.deg2rad(dB["dec"]))*np.cos(np.deg2rad(dB["ra"])), np.cos(np.deg2rad(dB["dec"]))*np.sin(np.deg2rad(dB["ra"])), np.sin(np.deg2rad(dB["dec"]))])
    dt_ab = jtB - jtA
    pts = []
    t_lo = min(jtA, dyn.mjd_utc_to_jd_tdb(target_mjd)) - 0.5
    t_hi = max(jtA, dyn.mjd_utc_to_jd_tdb(target_mjd)) + 0.5
    for z0 in np.linspace(-0.22, 0.22, 13):
        rhoA = (roA + (dA_nom + z0) * uA) - dyn.sp_jup(jtA)
        if np.linalg.norm(rhoA) > 0.36: continue
        for vz in np.linspace(-0.0022, 0.0022, 5):
            rhoB = (roB + (dB_nom + z0 + vz * dt_ab) * uB) - dyn.sp_jup(jtB)
            v0 = (rhoB - rhoA) / dt_ab - 0.5 * dyn.accel(jtA, rhoA) * dt_ab
            if 0.5*np.dot(v0, v0) - jo.GM_JUP / np.linalg.norm(rhoA) >= 0: continue
            ev = dyn.propagate(jtA, np.concatenate([rhoA, v0]), t_lo, t_hi, rtol=1e-7, atol=1e-9)
            rp, dp, _ = dyn.predict_radec(ev, target_mjd)
            rp2, dp2, _ = dyn.predict_radec(ev, target_mjd + 0.5/24.0)
            cosd = np.cos(np.deg2rad(dp))
            vr = ((rp2 - rp + 180)%360 - 180) * cosd * 7200.0
            vd = (dp2 - dp) * 7200.0
            pts.append((float(rp), float(dp), float(vr), float(vd)))
    return pts

def curved_locus_soda_stack(pids, fan_pts, mag_ref, gaia, locus_tol_arcsec=20.0):
    """
    Fetch 3 calibrated CFHT SODA cutouts covering the entire 1D curved N-body fan,
    subtract static stars, shift-and-stack at the fan's mean velocity, and return ALL
    clean moving point-source candidates lying within locus_tol_arcsec of the 1D curve!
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
    rad_arc = min(175.0, half_span_arc + locus_tol_arcsec + 25.0)
    rad_deg = rad_arc / 3600.0

    # Fetch SODA cutouts
    frames = []
    for pid in pids[:3]:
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
    scale = 0.187
    half_g = int(np.ceil((rad_arc - 10.0) / scale))
    grid_1d = np.arange(-half_g, half_g + 1) * scale
    xi_g, eta_g = np.meshgrid(grid_1d, grid_1d)

    # Project fan locus into (xi, eta) around (ra_c, dec_c)
    xi_f, eta_f = radec_to_tan(ras_f, decs_f, ra_c, dec_c)

    static_imgs = []
    for c in frames:
        ra_st, dec_st = tf.tan_to_radec(xi_g - c["ox"], eta_g - c["oy"], ra_c, dec_c)
        px_st, py_st = c["w"].all_world2pix(ra_st, dec_st, 0)
        im_st = map_coordinates(c["sub"], [py_st, px_st], order=1, mode="constant", cval=np.nan)
        static_imgs.append(im_st / c["rms"])

    st_stack = np.nanmedian(np.stack(static_imgs, axis=0), axis=0)
    star_bad = st_stack > 3.5

    clean_shifts = []
    for k, c in enumerate(frames):
        dt_h = (c["mjd"] - mjd_mid) * 24.0
        sub_k = static_imgs[k] - np.where(np.isfinite(st_stack) & (st_stack > 2.5), st_stack, 0.0)
        ix_m = (xi_g + vra_m * dt_h) / scale + half_g
        iy_m = (eta_g + vdec_m * dt_h) / scale + half_g
        sh_k = map_coordinates(np.nan_to_num(sub_k, nan=0.0), [iy_m, ix_m], order=1, mode="constant", cval=np.nan)
        bm_k = map_coordinates(star_bad.astype(np.float32), [iy_m, ix_m], order=0, mode="constant", cval=1.0) > 0.5
        sh_k = np.where(bm_k, np.nan, sh_k)
        clean_shifts.append(sh_k)

    cube = np.stack(clean_shifts, axis=0)
    if len(frames) >= 3:
        stack = np.nanmedian(cube, axis=0)
        stack = np.where(np.sum(np.isfinite(cube), axis=0) >= 2, stack, 0.0)
    else:
        stack = np.nanmin(cube, axis=0)
        stack = np.where(np.isfinite(stack), stack, 0.0)

    kern = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]], dtype=np.float64)
    kern /= np.sqrt(np.sum(kern**2))
    st_f = np.ascontiguousarray(np.nan_to_num(stack, nan=0.0), dtype=np.float64)
    conv = convolve(st_f, kern)
    nz = conv[conv != 0]
    if len(nz) < 100:
        return []
    conv_mad = float(1.4826 * np.median(np.abs(nz - np.median(nz))))
    if conv_mad <= 0:
        return []
    snr_map = conv / conv_mad

    # Build mask along the 1D curved N-body locus (within locus_tol_arcsec of any fan point!)
    # Fast downsampled distance check via broadcasting over <=65 fan points
    dmin2 = np.full(xi_g.shape, 1e12, dtype=np.float32)
    for xf, yf in zip(xi_f, eta_f):
        d2 = (xi_g - xf)**2 + (eta_g - yf)**2
        dmin2 = np.minimum(dmin2, d2)
    locus_mask = dmin2 <= (locus_tol_arcsec**2)

    objs = sep.extract(np.ascontiguousarray(np.where(locus_mask, snr_map, 0.0), dtype=np.float32), 4.2, minarea=3)
    if len(objs) == 0:
        return []

    cands = []
    for o in objs:
        ox_p, oy_p = float(o["x"]), float(o["y"])
        xi_c = (ox_p - half_g) * scale
        eta_c = (oy_p - half_g) * scale
        peak_snr = float(o["peak"])
        # Measure in each individual frame
        det_list = []
        n_pos = 0
        for c in frames:
            dt_h = (c["mjd"] - mjd_mid) * 24.0
            ra_k, dec_k = tf.tan_to_radec(xi_c + vra_m * dt_h, eta_c + vdec_m * dt_h, ra_c, dec_c)
            ra_raw, dec_raw = tf.tan_to_radec(xi_c + vra_m * dt_h - c["ox"], eta_c + vdec_m * dt_h - c["oy"], ra_c, dec_c)
            px_k, py_k = c["w"].all_world2pix(ra_raw, dec_raw, 0)
            lx, ly = float(px_k), float(py_k)
            ny_s, nx_s = c["sub"].shape
            if not (8 <= lx <= nx_s - 9 and 8 <= ly <= ny_s - 9):
                continue
            fl, fle, _ = sep.sum_circle(c["sub"], np.array([lx]), np.array([ly]), 2.8, err=c["rms"], gain=1.6)
            fval = float(fl[0]); fsnr = float(fl[0] / max(fle[0], 1e-6))
            if fsnr >= 1.5:
                n_pos += 1
            if fsnr >= 2.8:
                xw, yw, wf = sep.winpos(c["sub"], np.array([lx]), np.array([ly]), 1.4)
                if wf[0] == 0 and np.hypot(xw[0] - lx, yw[0] - ly) < 2.0:
                    r_w, d_w = c["w"].all_pix2world(xw[0], yw[0], 0)
                    xi_w, eta_w = radec_to_tan(float(r_w), float(d_w), ra_c, dec_c)
                    ra_k, dec_k = tf.tan_to_radec(xi_w + c["ox"], eta_w + c["oy"], ra_c, dec_c)
            mag_k = float(-2.5 * np.log10(max(fval, 1.0)) + c["zp"]) if fval > 0 else np.nan
            det_list.append({
                "expnum": c["expnum"], "stn": "T14", "mjd": c["mjd"],
                "ra": float(ra_k), "dec": float(dec_k),
                "mag": round(mag_k, 2) if np.isfinite(mag_k) else None,
                "snr": round(fsnr, 1), "stack_snr": round(peak_snr, 1),
            })
        if n_pos >= max(2, len(frames) - 1) and len(det_list) >= 2:
            mags_ok = [d["mag"] for d in det_list if d["mag"] is not None]
            mag_m = float(np.median(mags_ok)) if mags_ok else 99.0
            if abs(mag_m - mag_ref) <= 1.6:
                cands.append((peak_snr, mag_m, det_list))

    cands.sort(key=lambda x: -x[0])
    return cands[:5]

def main():
    import socket
    socket.getaddrinfo("ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", 443)
    t0 = time.time()
    dyn = JupDynamics0103()
    gaia = tf.load_gaia_catalog(2003.15)
    with open(f"{BASE}/tierA_vetted.json") as f: vetted = json.load(f)
    with open(f"{BASE}/subaru_tracklets.json") as f: trks = {t["id"]: t for t in json.load(f)}
    with open(f"{PROJ}/cfht_2003_triplets.json") as f: cfht_trips = json.load(f)
    with open(f"{BASE}/feb_to_mar_subaru_links.json") as f: mar_links = {x["id"]: x for x in json.load(f)}

    # 1. Quick verification of our 3 Feb->Mar 29-day candidate links (012, 014, 1940) at Feb 24-26 CFHT!
    print("=== PART 1: Verify Feb->Mar 29-day Subaru links at Feb 24-26 CFHT ===", flush=True)
    for tid in ("SUB_2003Feb_012", "SUB_2003Feb_014", "SUB_2003Feb_1940"):
        ml = mar_links.get(tid)
        if not ml or not ml["solutions"]: continue
        for si, s in enumerate(ml["solutions"][:2]):
            ev = dyn.propagate(s["epoch_jd"], np.array(s["y_fit"]), dyn.mjd_utc_to_jd_tdb(52693.0), dyn.mjd_utc_to_jd_tdb(52699.0))
            def pfn(mjd, ev=ev):
                rp, dp, _ = dyn.predict_radec(ev, mjd)
                return float(rp), float(dp)
            for ct in cfht_trips:
                if not (52694 <= ct["day"] <= 52698): continue
                rp, dp = pfn(ct["mjd"])
                cosd = np.cos(np.deg2rad(dp))
                if abs(rp - ct["ra"])*cosd < 0.48 and abs(dp - ct["dec"]) < 0.48:
                    rp2, dp2 = pfn(ct["mjd"] + 0.5/24.0)
                    vp = (((rp2-rp+180)%360-180)*cosd*7200, (dp2-dp)*7200, rp, dp)
                    res = ssr.shift_and_stack_recover(ct["pids"], pfn, vp, trks[tid]["mag_med"], gaia, radius_deg=0.02, search_arcsec=20.0)
                    if res:
                        print(f"  [3-EPOCH CONFIRMED!!] {tid} sol#{si} in {ct['day']} {ct['target']}: stack_snr={res[0]['stack_snr']:.1f} mags={[round(o['mag'],2) for o in res]}", flush=True)
                    else:
                        print(f"  [no hit] {tid} sol#{si} in {ct['day']} {ct['target']} at ({rp:.4f},{dp:+.4f})", flush=True)

    # 2. Curved 1D N-body locus SODA shift-stack on Feb 24-26 CFHT for 2 faint known controls + ALL 14 verified unknown Feb 2003 Subaru moons!
    print("\n=== PART 2: Curved 1D N-body SODA Shift-Stack on Feb 24-26 CFHT ===", flush=True)
    ctrl_ids = ["SUB_2003Feb_020", "SUB_2003Feb_015"]  # S/2017 J 18 (R=23.52), S/2021 J 4 (R=23.49)
    unk_ids = [r["id"] for r in vetted if r["stamps_pass"] and r["epoch"] == "2003_Feb"]
    all_targets = ctrl_ids + unk_ids

    confirmed = []
    for tid in all_targets:
        t = trks[tid]
        lbl = t["known_moon"] or tid
        feb_obs = [{"obs_id": d["obs_id"], "stn": "T09", "mjd": d["mjd"], "ra": d["ra"], "dec": d["dec"], "mag": d["mag"]} for d in t["dets"]]
        # Find overlapping Feb 24-26 triplets using fan at MJD 52694.45
        fan0 = build_bound_fan(t, dyn, 52694.45)
        if not fan0:
            print(f"  {tid:16s} ({lbl:16s}): no bound fan", flush=True)
            continue
        ra_m = float(np.mean([p[0] for p in fan0])); dec_m = float(np.mean([p[1] for p in fan0]))
        cosd = np.cos(np.deg2rad(dec_m))
        ov_trips = []
        for ct in cfht_trips:
            if not (52694 <= ct["day"] <= 52697): continue
            if abs(ra_m - ct["ra"]) * cosd < 0.52 and abs(dec_m - ct["dec"]) < 0.52:
                ov_trips.append(ct)
        ov_trips.sort(key=lambda x: (x["day"], np.hypot((x["ra"]-ra_m)*cosd, x["dec"]-dec_m)))
        print(f"\n  {tid:16s} ({lbl:16s} R={t['mag_med']:.2f} n={len(t['dets'])} {t['n_nights']}n) -> {len(ov_trips)} Feb24-26 triplets: {[x['target'] for x in ov_trips[:4]]}", flush=True)

        best_link = None
        for ct in ov_trips[:3]:
            fan = build_bound_fan(t, dyn, ct["mjd"])
            cands = curved_locus_soda_stack(ct["pids"], fan, t["mag_med"], gaia, locus_tol_arcsec=22.0)
            for snr_st, mag_st, dets_cf in cands:
                obs_2e = feb_obs + dets_cf
                mirrors = dyn.fit_observations(obs_2e, return_both_mirrors=True, compute_cov=True, max_nfev=40)
                valid_m = [f for f in mirrors if f["rms_2d"] <= 0.28 and is_physically_valid_orbit(f["elements"], strict=True)]
                if valid_m:
                    bf = min(valid_m, key=lambda x: x["rms_2d"])
                    el = bf["elements"]
                    print(f"    [FEB24 HIT!!] {ct['day']} {ct['target']} stack_snr={snr_st:.1f} R_cf={mag_st:.2f} | rms={bf['rms_2d']:.3f}\" a={el['a_km']/1e6:.2f}Mkm e={el['e']:.3f} i={el['i']:.1f}d", flush=True)
                    # IMMEDIATELY try extending this 18-20d orbit to Mar 25-27 & Apr 25-30 CFHT!
                    ext_hits = []
                    for mi, fm in enumerate(valid_m[:2]):
                        ev_m = dyn.propagate(fm["epoch_jd"], np.array(fm["y_fit"]), dyn.mjd_utc_to_jd_tdb(52693.0), dyn.mjd_utc_to_jd_tdb(52762.0))
                        def pfn_m(mjd, ev=ev_m):
                            rp, dp, _ = dyn.predict_radec(ev, mjd)
                            return float(rp), float(dp)
                        for ct2 in cfht_trips:
                            if not (52722 <= ct2["day"] <= 52762): continue
                            rp2, dp2 = pfn_m(ct2["mjd"])
                            c2 = np.cos(np.deg2rad(dp2))
                            if abs(rp2 - ct2["ra"]) * c2 < 0.47 and abs(dp2 - ct2["dec"]) < 0.47:
                                rp2b, dp2b = pfn_m(ct2["mjd"] + 0.5/24.0)
                                vp2 = (((rp2b-rp2+180)%360-180)*c2*7200, (dp2b-dp2)*7200, rp2, dp2)
                                res2 = ssr.shift_and_stack_recover(ct2["pids"], pfn_m, vp2, t["mag_med"], gaia, radius_deg=0.025, search_arcsec=45.0)
                                if res2:
                                    obs_3e = obs_2e + [{"stn": "T14", "expnum": o["expnum"], "mjd": o["mjd"], "ra": o["ra"], "dec": o["dec"], "mag": o["mag"]} for o in res2]
                                    f3 = dyn.fit_observations(obs_3e, t0_jd=fm["epoch_jd"], y0_init=np.array(fm["y_fit"]), compute_cov=True, max_nfev=45)
                                    if f3 and f3["rms_2d"] <= 0.30 and is_physically_valid_orbit(f3["elements"], strict=True):
                                        el3 = f3["elements"]
                                        print(f"      [3-EPOCH {f3['arc_days']:.0f}d CONFIRMED!!] +{ct2['day']} {ct2['target']} stack_snr={res2[0]['stack_snr']:.1f} | rms={f3['rms_2d']:.3f}\" a={el3['a_km']/1e6:.2f}Mkm e={el3['e']:.3f} i={el3['i']:.1f}d", flush=True)
                                        ext_hits.append({"day": ct2["day"], "target": ct2["target"], "obs": res2, "fit3": f3})
                                        break
                        if ext_hits:
                            break
                    entry = {
                        "id": tid, "known": t["known_moon"], "R_sub": t["mag_med"],
                        "feb24_day": ct["day"], "feb24_target": ct["target"],
                        "stack_snr": round(snr_st, 1), "R_cfht": round(mag_st, 2),
                        "feb_obs": feb_obs, "feb24_obs": dets_cf, "fit_2e": bf, "mirrors_2e": valid_m[:2],
                        "extensions": ext_hits,
                    }
                    if best_link is None or (len(ext_hits), -bf["rms_2d"]) > (len(best_link["extensions"]), -best_link["fit_2e"]["rms_2d"]):
                        best_link = entry
            if best_link and best_link["extensions"]:
                break
        if best_link:
            confirmed.append(best_link)

    out_p = f"{BASE}/subaru_feb24_soda_recoveries.json"
    with open(out_p, "w") as f:
        json.dump(confirmed, f, indent=1)
    print(f"\nDONE in {time.time()-t0:.1f}s! Recovered {len(confirmed)}/{len(all_targets)} targets on Feb 24-26 CFHT ({sum(1 for c in confirmed if c['extensions'])} with 3-epoch 50-80d confirmation!)", flush=True)

if __name__ == "__main__":
    main()
