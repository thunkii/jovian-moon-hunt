import os, sys, json, time, socket, warnings
import numpy as np
from scipy.interpolate import CubicSpline
warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
SCRATCH = "/Users/maia/.gemini/antigravity/brain/6f2d6324-f61a-43e3-87a4-bffabd104c8c/scratch"
sys.path.insert(0, PROJ); sys.path.insert(0, BASE)

import jup_orbit as jo
import triplet_finder as tf
from step4_link_subaru_cfht import JupDynamics0103, is_physically_valid_orbit
from step4b_vet_skybot_and_stamps import query_skybot
from run2_cfht_soda_recover import fetch_and_search_cfht_triplet
from run2_vet_stamps_and_skybot import write_png
from link_remaining_4 import parse_mpc80_file

def main():
    socket.getaddrinfo("ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", 443)
    t0 = time.time()
    dyn = JupDynamics0103()
    gaia = tf.load_gaia_catalog(2003.15)
    cfht_all = json.load(open(f"{PROJ}/cfht_2003_triplets.json"))
    km03 = json.load(open(f"{PROJ}/known_jup_moons_2003.json"))
    obs252 = sorted(parse_mpc80_file(f"{PROJ}/astrometry_jmrd_t09_linked/JMRD252.txt")["JMRD252"], key=lambda x: x["mjd"])

    # Verified Feb 25 + Mar 25 + Mar 27 detections from task-3120
    extra_dets = [
        {"pid": "691633p", "stn": "T14", "mjd": 52695.45777, "ra": 134.18283, "dec": 17.60913, "mag": 24.01},
        {"pid": "691637p", "stn": "T14", "mjd": 52695.47022, "ra": 134.18162, "dec": 17.60948, "mag": 23.70},
        {"pid": "691641p", "stn": "T14", "mjd": 52695.48178, "ra": 134.18033, "dec": 17.60979, "mag": 24.06},
        {"pid": "696077p", "stn": "T14", "mjd": 52723.28078, "ra": 132.35072, "dec": 18.18139, "mag": 24.60},
        {"pid": "696083p", "stn": "T14", "mjd": 52723.29704, "ra": 132.35023, "dec": 18.18154, "mag": 24.16},
        {"pid": "696089p", "stn": "T14", "mjd": 52723.31153, "ra": 132.34985, "dec": 18.18172, "mag": 24.17},
        {"pid": "696265p", "stn": "T14", "mjd": 52725.29888, "ra": 132.30504, "dec": 18.19875, "mag": 24.51},
        {"pid": "696271p", "stn": "T14", "mjd": 52725.31397, "ra": 132.30462, "dec": 18.19885, "mag": 23.79},
        {"pid": "696278p", "stn": "T14", "mjd": 52725.33303, "ra": 132.30428, "dec": 18.19898, "mag": 23.56},
    ]
    obs13 = sorted(obs252 + extra_dets, key=lambda x: x["mjd"])
    f13 = dyn.fit_observations(obs13, compute_cov=True, max_nfev=80)
    ev13 = dyn.propagate(f13["epoch_jd"], np.array(f13["y_fit"]), dyn.mjd_utc_to_jd_tdb(52282.0), dyn.mjd_utc_to_jd_tdb(52765.0), rtol=1e-9, atol=1e-11)

    # 1. Known-moon check at Feb 25 & Mar 27
    print("=== 1. KNOWN MOON & SKYBOT CHECK ON JMRD252 50-DAY ORBIT ===")
    for tag, mjd_c, ra_c, dec_c in [("Feb25", 52695.47022, 134.18162, 17.60948), ("Mar25", 52723.29704, 132.35023, 18.18154), ("Mar27", 52725.31397, 132.30462, 18.19885)]:
        cosd = np.cos(np.deg2rad(dec_c))
        km_near = sorted([(np.hypot((ra_c - float(CubicSpline(m["mjd"], m["ra"])(mjd_c)))*cosd, dec_c - float(CubicSpline(m["mjd"], m["dec"])(mjd_c)))*3600, m["name"]) for m in km03.values()])[:2]
        sb = query_skybot(mjd_c, ra_c, dec_c, radius_arcsec=35.0)
        print(f"  {tag}: nearest_known={[(round(x[0],1), x[1]) for x in km_near]} | skybot={sb[:1] if sb else 'CLEAR'}")

    # 2. Check April 25 (52754 field02) & April 27 (52756 field02) CFHT!
    print("\n=== 2. SEARCH APRIL 25 & APRIL 27 CFHT field02 WITH LOCKED 50-DAY ORBIT ===")
    vis_rows = []
    obs_final = list(obs13)
    apr_hits = []
    for day, name in [(52754, "field02"), (52756, "field02")]:
        ct = [c for c in cfht_all if c["day"] == day and c["target"] == name][0]
        rp, dp, _ = dyn.predict_radec(ev13, ct["mjd"])
        rp2, dp2, _ = dyn.predict_radec(ev13, ct["mjd"] + 0.5/24.0)
        vr = ((rp2 - rp + 180)%360 - 180)*np.cos(np.deg2rad(dp))*7200
        vd = (dp2 - dp)*7200
        fan = [(float(rp), float(dp), float(vr), float(vd))]
        cands, _ = fetch_and_search_cfht_triplet(ct["pids"], fan, 24.0, gaia, locus_tol_arcsec=20.0, max_rad_arc=80.0)
        print(f"  {day} {name} pred=({rp:.5f},{dp:+.5f}) v=({vr:+.2f},{vd:+.2f}): {len(cands)} cands within 20\"")
        for c in cands[:4]:
            ms = dyn.fit_observations(sorted(obs_final + c["dets"], key=lambda x: x["mjd"]), return_both_mirrors=True, compute_cov=True, max_nfev=70)
            vm = [f for f in ms if f["rms_2d"] <= 0.30 and is_physically_valid_orbit(f["elements"], strict=True)]
            if not vm: continue
            bf = min(vm, key=lambda x: x["rms_2d"])
            el = bf["elements"]; sig = bf["sigma"]
            sb = query_skybot(c["dets"][0]["mjd"], c["dets"][0]["ra"], c["dets"][0]["dec"], radius_arcsec=30.0)
            sb_ok = not (sb and sb[0]["sep_arcsec"] <= 18.0)
            print(f"    [APR HIT!!] {day} {name} n={c['n_dets']} st={c['stack_snr']} R={c['R_cfht']} snrs={c['snrs']} rms_cf={c['rms_cfht']}\" | ORB rms={bf['rms_2d']:.3f}\" a={el['a_km']/1e6:.3f}±{sig['a_km']/1e6:.3f} e={el['e']:.4f}±{sig['e']:.4f} i={el['i']:.2f}±{sig['i']:.2f}d skybot_ok={sb_ok}")
            vis_rows.append((f"JMRD252 {day} {name} n={c['n_dets']} R={c['R_cfht']} rms={bf['rms_2d']:.3f}\"", c["stamps_vis"]))
            if sb_ok:
                apr_hits.append({"day": day, "target": name, "cand": {k: v for k, v in c.items() if k != "stamps_vis"}, "fit": bf})
                obs_final = sorted(obs_final + c["dets"], key=lambda x: x["mjd"])
                ev13 = dyn.propagate(bf["epoch_jd"], np.array(bf["y_fit"]), dyn.mjd_utc_to_jd_tdb(52282.0), dyn.mjd_utc_to_jd_tdb(52765.0), rtol=1e-9, atol=1e-11)
                break

    if vis_rows:
        sc = 3; tile = 31*sc; pad = 4
        H = len(vis_rows)*(tile+pad)+pad; W = 6*(tile+pad)+pad
        canvas = np.full((H, W, 3), 230, dtype=np.uint8)
        for ri, (lbl, spairs) in enumerate(vis_rows):
            y0 = pad + ri*(tile+pad)
            for ci, (im_d, im_r) in enumerate(spairs[:3]):
                for sub_i, (arr, col_rgb) in enumerate([(im_d, (220,30,30)), (im_r, (30,60,220))]):
                    x0 = pad + (2*ci + sub_i)*(tile+pad)
                    if arr is None: continue
                    norm = np.clip((np.nan_to_num(arr, nan=0.0) - (-1.5)) / (6.5 - (-1.5)), 0.0, 1.0)
                    gray = ((1.0 - norm)*255.0).astype(np.uint8)
                    up = np.repeat(np.repeat(gray[::-1], sc, axis=0), sc, axis=1)
                    canvas[y0:y0+tile, x0:x0+tile] = up[:, :, None]
                    c = 15*sc + 1
                    canvas[y0+c, x0+c-12:x0+c-6] = col_rgb; canvas[y0+c, x0+c+6:x0+c+12] = col_rgb
                    canvas[y0+c-12:y0+c-6, x0+c] = col_rgb; canvas[y0+c+6:y0+c+12, x0+c] = col_rgb
        write_png(f"{SCRATCH}/jmrd252_apr_stamps.png", canvas)
        print("Saved jmrd252_apr_stamps.png")

    # 3. Also check 2002 Jan 10-11 Subaru predicted position!
    rp02, dp02, _ = dyn.predict_radec(ev13, 52284.25)
    print(f"\n2002-01-10.25 backward prediction: ({rp02:.4f}, {dp02:+.4f})")
    frames_sub = json.load(open(f"{BASE}/frame_index.json"))
    cov02 = [fr["obs_id"] for fr in frames_sub if fr["epoch"] == "2002_Jan" and any(bb[1]-0.05 <= rp02 <= bb[2]+0.05 and bb[3]-0.05 <= dp02 <= bb[4]+0.05 for bb in fr["ccd_bboxes"])]
    print(f"2002 Jan Subaru frames near prediction: {cov02}")

    def clean_j(o):
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating, np.integer)): return o.item()
        if isinstance(o, dict): return {k: clean_j(v) for k, v in o.items()}
        if isinstance(o, list): return [clean_j(x) for x in o]
        return o
    with open(f"{BASE}/jmrd252_final_data.json", "w") as f:
        json.dump(clean_j({"obs13": obs13, "obs_final": obs_final, "apr_hits": apr_hits}), f, indent=1)
    print(f"DONE in {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
