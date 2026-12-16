import re, sys, math
from datetime import datetime
import numpy as np
sys.path.insert(0, "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003")
import jup_orbit as jo
import verify_candidates as vc
import find_tracklets as ft

def parse_mpc80(path):
    mjd0 = datetime(1858, 11, 17)
    objs = {}
    with open(path) as f:
        for raw in f:
            line = raw.rstrip("\r\n")
            if len(line) < 78 or not line.strip():
                continue
            desig = line[0:12].strip()
            # Date in cols 16-32 (0-based 15:32)
            dstr = line[15:32].strip()
            parts = dstr.split()
            yr, mo, dy = int(parts[0]), int(parts[1]), float(parts[2])
            d_int = int(math.floor(dy))
            frac = dy - d_int
            mjd = (datetime(yr, mo, d_int) - mjd0).total_seconds() / 86400.0 + frac
            # RA in cols 33-44 (0-based 32:44)
            ras = line[32:44].strip().split()
            ra = (float(ras[0]) + float(ras[1])/60.0 + float(ras[2])/3600.0) * 15.0
            # Dec in cols 45-56 (0-based 44:56)
            decs = line[44:56].strip().split()
            sg = -1.0 if decs[0].startswith("-") else 1.0
            dec = sg * (abs(float(decs[0])) + float(decs[1])/60.0 + float(decs[2])/3600.0)
            mag_s = line[65:70].strip()
            mag = float(mag_s) if mag_s else None
            band = line[70:71].strip()
            stn = line[77:80].strip()
            objs.setdefault(desig, []).append({
                "desig": desig, "mjd": mjd, "year": yr, "date_tag": f"{yr}-{mo:02d}-{d_int:02d}",
                "ra": ra, "dec": dec, "mag": mag, "band": band, "stn": stn, "raw": line
            })
    return objs

def residuals_for_fit(fit, obs, dyn):
    ev = dyn.propagate(fit["epoch_jd"], np.array(fit["y_fit"]), min(o["mjd"] for o in obs)+2400000.5-1.0, max(o["mjd"] for o in obs)+2400000.5+1.0, rtol=1e-11, atol=1e-13)
    res = []
    for o in obs:
        rp, dp, _ = dyn.predict_radec(ev, o["mjd"])
        cosd = np.cos(np.deg2rad(o["dec"]))
        dra = ((o["ra"] - rp + 180.0) % 360.0 - 180.0) * cosd * 3600.0
        ddec = (o["dec"] - dp) * 3600.0
        res.append((o["date_tag"], o["stn"], float(dra), float(ddec), float(np.hypot(dra, ddec))))
    return res

if __name__ == "__main__":
    dyn = jo.JupDynamics()
    known = ft.load_known_moons()
    objs = parse_mpc80("/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003/jmrd_input.txt")
    print(f"Parsed {len(objs)} JMRD objects.")
    for desig, all_obs in sorted(objs.items()):
        obs2003 = [o for o in all_obs if o["year"] == 2003]
        t14_2003 = [o for o in obs2003 if o["stn"] == "T14"]
        if not t14_2003:
            continue
        nights = sorted(set((o["date_tag"], o["stn"]) for o in obs2003))
        other_yrs = sorted(set(o["year"] for o in all_obs if o["year"] != 2003))
        print(f"\n==================== {desig} (2003 nights={nights}, other_yrs={other_yrs}) ====================")
        # Check known moon match on first 2003 T09 obs and each 2003 T14 night
        for dt_tag, stn in nights:
            o0 = [o for o in obs2003 if o["date_tag"] == dt_tag and o["stn"] == stn][0]
            kn, _, kd = ft.match_known_moon(o0["mjd"], o0["ra"], o0["dec"], known, tol_arcsec=15.0)
            if kn:
                print(f"  [KNOWN MOON MATCH on {dt_tag} {stn}]: {kn} (d={kd:.2f}\")")

        # Fit ALL 2003 observations (all 3 branches)
        fits = dyn.fit_observations(obs2003, return_both_mirrors=True, compute_cov=False, max_nfev=60)
        fits.sort(key=lambda x: x["rms_2d"])
        if not fits:
            print("  *** NO BOUND 2003 JOVICENTRIC FIT FOUND!! ***")
            # Try best unconstrained fit (return_both_mirrors=False)
            fb = dyn.fit_observations(obs2003, return_both_mirrors=False, compute_cov=False, max_nfev=60)
            if fb:
                el = fb["elements"]
                print(f"  Best (unbound) fit: rms={fb['rms_2d']:.3f}\" bound={el['bound']} a={el['a_km']/1e6:.2f}Mkm e={el['e']:.3f} i={el['i']:.1f}")
        else:
            best = fits[0]
            el = best["elements"]
            print(f"  ALL 2003 ({len(obs2003)} obs, {best['arc_days']:.1f}d): rms={best['rms_2d']:.3f}\" a={el['a_km']/1e6:.3f}Mkm e={el['e']:.4f} i={el['i']:.2f}deg (q={el['q_km']/1e6:.2f}, Q={el['Q_km']/1e6:.2f})")
            for idx_b, fb in enumerate(fits[1:], 2):
                eb = fb["elements"]
                print(f"    alt branch #{idx_b}: rms={fb['rms_2d']:.3f}\" a={eb['a_km']/1e6:.3f}Mkm e={eb['e']:.4f} i={eb['i']:.2f}deg")
            # Per-night residuals
            res = residuals_for_fit(best, obs2003, dyn)
            by_n = {}
            for dt_tag, stn, dra, ddec, dr in res:
                by_n.setdefault((dt_tag, stn), []).append((dra, ddec, dr))
            for (dt_tag, stn), rlst in sorted(by_n.items()):
                rms_n = np.sqrt(np.mean([x[2]**2 for x in rlst]))
                mdra = np.mean([x[0] for x in rlst]); mddec = np.mean([x[1] for x in rlst])
                flag = "  <--- LARGE RESIDUAL!!" if rms_n > 0.35 else ""
                print(f"    night {dt_tag} {stn} ({len(rlst)} obs): mean=({mdra:+.2f}\", {mddec:+.2f}\") rms={rms_n:.3f}\"{flag}")

        # Also check pure heliocentric fit on ALL 2003 obs
        hel = vc.fit_heliocentric_no_jup(obs2003, dyn)
        print(f"  Pure heliocentric fit: rms={hel['helio_rms_2d']:.2f}\" (a_h={hel['helio_a_au']:.2f}AU, e_h={hel['helio_e']:.2f})")

        # Leave-one-T14-night-out test!
        t14_dates = sorted(set(o["date_tag"] for o in t14_2003))
        if len(nights) >= 3:
            for drop_dt in t14_dates:
                sub = [o for o in obs2003 if not (o["date_tag"] == drop_dt and o["stn"] == "T14")]
                if len(set(o["date_tag"] for o in sub)) < 2:
                    continue
                fs = dyn.fit_observations(sub, return_both_mirrors=True, compute_cov=False, max_nfev=60)
                fs.sort(key=lambda x: x["rms_2d"])
                if fs:
                    es = fs[0]["elements"]
                    # Predict dropped T14 night!
                    ev = dyn.propagate(fs[0]["epoch_jd"], np.array(fs[0]["y_fit"]), min(o["mjd"] for o in obs2003)+2400000.5-1.0, max(o["mjd"] for o in obs2003)+2400000.5+1.0)
                    dropped = [o for o in obs2003 if o["date_tag"] == drop_dt and o["stn"] == "T14"]
                    offs = []
                    for o in dropped:
                        rp, dp, _ = dyn.predict_radec(ev, o["mjd"])
                        cosd = np.cos(np.deg2rad(o["dec"]))
                        offs.append((((o["ra"]-rp+180)%360-180)*cosd*3600, (o["dec"]-dp)*3600))
                    mdra = np.mean([x[0] for x in offs]); mddec = np.mean([x[1] for x in offs])
                    print(f"  DROP {drop_dt} T14 -> rms={fs[0]['rms_2d']:.3f}\" (a={es['a_km']/1e6:.2f}, e={es['e']:.3f}, i={es['i']:.1f}) | dropped offset=({mdra:+.2f}\", {mddec:+.2f}\")")
