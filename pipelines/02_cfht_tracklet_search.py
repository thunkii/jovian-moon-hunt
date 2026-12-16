#!/usr/bin/env python3
"""Stage 2: CFHT MegaPrime (2003) CADC TAP query and moving-tracklet search within Jupiter's Hill sphere.

Demonstrates the archival CFHT survey workflow:
  1. Query CADC TAP (`caom2.Observation`/`caom2.Plane`) for 2003 Feb-Apr MegaPrime frames near Jupiter.
  2. Extract Gaia-calibrated source catalogs from 3-visit triplets via SEP.
  3. Reject stationary stars adaptively and detect linear tracklets moving within ±3.2"/hr of Jupiter.
"""
import argparse
import json
import math
import ssl
import sys
import urllib.parse
import urllib.request
from pathlib import Path
import certifi
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import WORK_DIR
from jovian_moons.dynamics import JupDynamics
from jovian_moons.imaging import extract_sources_sep, radec_to_tan

SSL_CTX = ssl.create_default_context(cafile=certifi.where())
CADC_TAP_URL = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def query_cadc_cfht_2003(mjd_min=52675.0, mjd_max=52745.0, ra_min=126.0, ra_max=142.0, dec_min=13.0, dec_max=22.0):
    """Query public CADC TAP for 2003 CFHT MegaPrime exposures covering Jupiter's Hill sphere."""
    adql = (
        "SELECT o.observationID, p.productID, o.target_name, "
        "p.time_bounds_lower, p.time_exposure, p.energy_bandpassName, "
        "p.position_bounds_cval1, p.position_bounds_cval2, p.calibrationLevel "
        "FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE o.collection = 'CFHT' AND o.instrument_name = 'MegaPrime' "
        f"AND p.calibrationLevel >= 2 "
        f"AND p.time_bounds_lower BETWEEN {mjd_min} AND {mjd_max} "
        f"AND p.position_bounds_cval1 BETWEEN {ra_min} AND {ra_max} "
        f"AND p.position_bounds_cval2 BETWEEN {dec_min} AND {dec_max} "
        "ORDER BY p.time_bounds_lower"
    )
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "tsv", "QUERY": adql})
    req = urllib.request.Request(f"{CADC_TAP_URL}?{params}", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as resp:
        return resp.read().decode("utf-8", errors="replace")


def find_triplet_tracklets(cats, vra_jup, vdec_jup, v_tol=3.2, rms_max=0.45):
    """Find 3-detection linear moving tracklets within v_tol (arcsec/hr) of Jupiter's sky motion."""
    cats = sorted(cats, key=lambda c: c["mjd"])
    t = np.array([c["mjd"] for c in cats])
    dt10_hr = (t[1] - t[0]) * 24.0
    dt20_hr = (t[2] - t[0]) * 24.0
    dt21_hr = (t[2] - t[1]) * 24.0

    ra0 = float(np.median(cats[0]["ra"]))
    dec0 = float(np.median(cats[0]["dec"]))
    pts = [np.column_stack(radec_to_tan(c["ra"], c["dec"], ra0, dec0)) for c in cats]

    v_j_mag = math.hypot(vra_jup, vdec_jup)
    stat_rad = min(0.85, max(0.35, 0.35 * v_j_mag * min(dt10_hr, dt21_hr)))
    trees = [cKDTree(p) for p in pts]
    moving = []
    for k in range(3):
        is_stat = np.zeros(len(pts[k]), dtype=bool)
        for j in range(3):
            if j != k:
                d, _ = trees[j].query(pts[k])
                is_stat |= d < stat_rad
        moving.append(np.where(~is_stat)[0])

    p0, p1, p2 = pts[0][moving[0]], pts[1][moving[1]], pts[2][moving[2]]
    if len(p0) == 0 or len(p1) == 0 or len(p2) == 0:
        return []

    tree1, tree2 = cKDTree(p1), cKDTree(p2)
    dx10, dy10 = vra_jup * dt10_hr, vdec_jup * dt10_hr
    r10 = v_tol * dt10_hr + 0.6

    tracklets = []
    for a_i in range(len(p0)):
        for b_i in tree1.query_ball_point(p0[a_i] + [dx10, dy10], r10):
            vx = (p1[b_i, 0] - p0[a_i, 0]) / dt10_hr
            vy = (p1[b_i, 1] - p0[a_i, 1]) / dt10_hr
            if math.hypot(vx - vra_jup, vy - vdec_jup) > v_tol:
                continue
            pred2 = p0[a_i] + np.array([vx * dt20_hr, vy * dt20_hr])
            for c_i in tree2.query_ball_point(pred2, 1.5):
                xs = np.array([p0[a_i, 0], p1[b_i, 0], p2[c_i, 0]])
                ys = np.array([p0[a_i, 1], p1[b_i, 1], p2[c_i, 1]])
                dt_hr = (t - t[0]) * 24.0
                px_fit = np.polyfit(dt_hr, xs, 1)
                py_fit = np.polyfit(dt_hr, ys, 1)
                rx = xs - np.polyval(px_fit, dt_hr)
                ry = ys - np.polyval(py_fit, dt_hr)
                rms = float(np.sqrt(np.mean(rx**2 + ry**2)))
                if rms <= rms_max:
                    idxs = [int(moving[0][a_i]), int(moving[1][b_i]), int(moving[2][c_i])]
                    tracklets.append({
                        "mjds": [float(x) for x in t],
                        "ras": [float(cats[k]["ra"][idxs[k]]) for k in range(3)],
                        "decs": [float(cats[k]["dec"][idxs[k]]) for k in range(3)],
                        "vra_arcsec_hr": float(px_fit[0]),
                        "vdec_arcsec_hr": float(py_fit[0]),
                        "dv_jup_arcsec_hr": float(math.hypot(px_fit[0] - vra_jup, py_fit[0] - vdec_jup)),
                        "rms_arcsec": rms,
                    })
    tracklets.sort(key=lambda x: x["rms_arcsec"])
    return tracklets


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--query-cadc", action="store_true", help="Query CADC TAP for 2003 CFHT MegaPrime survey frames")
    ap.add_argument("--triplet", nargs=3, metavar=("F1", "F2", "F3"), help="Run tracklet search on 3 FITS frames")
    ap.add_argument("--out", default=str(WORK_DIR / "cfht_2003_frames.tsv"), help="Output TSV or JSON path")
    args = ap.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if args.query_cadc:
        print("Querying CADC TAP for 2003 CFHT MegaPrime frames near Jupiter...")
        tsv = query_cadc_cfht_2003()
        out_path.write_text(tsv, encoding="utf-8")
        n_rows = max(0, len(tsv.strip().splitlines()) - 1)
        print(f"Saved {n_rows} CFHT MegaPrime plane records to {out_path}")
        return

    if args.triplet:
        dyn = JupDynamics()
        cats = []
        for fp in args.triplet:
            with fits.open(fp) as hdul:
                h = hdul[1] if len(hdul) > 1 and hdul[1].data is not None else hdul[0]
                hdr = h.header
                mjd = float(hdr.get("MJD-OBS", hdul[0].header.get("MJD-OBS", 0.0)))
                expt = float(hdr.get("EXPTIME", hdul[0].header.get("EXPTIME", 150.0)))
                w = WCS(hdr)
                _, _, objs, flux, snr = extract_sources_sep(h.data, thresh=2.5, minarea=4)
                keep = snr >= 4.0
                ra, dec = w.all_pix2world(objs["x"][keep], objs["y"][keep], 0)
                cats.append({"mjd": mjd + 0.5 * expt / 86400.0, "ra": ra, "dec": dec, "snr": snr[keep]})
        t_mid = float(np.mean([c["mjd"] for c in cats]))
        # Jupiter apparent sky velocity from 25-yr ephemeris
        r_obs1, t1 = dyn.obs_ssb_pos(t_mid - 1.0 / 48.0, "T14")
        r_obs2, t2 = dyn.obs_ssb_pos(t_mid + 1.0 / 48.0, "T14")
        d1, d2 = dyn.sp_jup(t1) - r_obs1, dyn.sp_jup(t2) - r_obs2
        ra1 = math.degrees(math.atan2(d1[1], d1[0]) % (2 * math.pi))
        dec1 = math.degrees(math.asin(d1[2] / np.linalg.norm(d1)))
        ra2 = math.degrees(math.atan2(d2[1], d2[0]) % (2 * math.pi))
        dec2 = math.degrees(math.asin(d2[2] / np.linalg.norm(d2)))
        vra_j = ((ra2 - ra1 + 180) % 360 - 180) * math.cos(math.radians(dec1)) * 3600.0
        vdec_j = (dec2 - dec1) * 3600.0
        trks = find_triplet_tracklets(cats, vra_j, vdec_j)
        out_path.write_text(json.dumps(trks, indent=2))
        print(f"Found {len(trks)} Jovian-velocity tracklets (Jupiter v=({vra_j:+.2f}, {vdec_j:+.2f})\"/hr) -> {out_path}")
        return

    ap.print_help()


if __name__ == "__main__":
    main()
