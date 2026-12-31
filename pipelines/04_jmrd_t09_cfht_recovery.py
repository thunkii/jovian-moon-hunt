#!/usr/bin/env python3
"""Stage 4: Targeted CADC SODA cutout recovery & N-body ephemeris prediction for JMRD candidates.

Given a short-arc MPC 80-column object (e.g. Subaru T09 detections of JMRD252), fits its
N-body Jovicentric orbit, predicts its sky position & rate at a target epoch (e.g. 2003-02-25
CFHT MegaPrime), optionally downloads a CADC SODA cutout, and checks IMCCE SkyBoT for asteroids.
"""
import argparse
import math
import sys
from pathlib import Path
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ASTROMETRY_DIR, WORK_DIR
from jovian_moons.dynamics import JupDynamics
from jovian_moons.imaging import download_cfht_soda_cutout, query_skybot
from jovian_moons.mpc import parse_mpc80_file


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", default=str(ASTROMETRY_DIR / "additional_moon_links.mpc"), help="Input MPC 80-col file")
    ap.add_argument("--target", default="JMRD252", help="Target designation inside input file")
    ap.add_argument("--mjd", type=float, default=52695.36, help="Target UTC MJD for ephemeris prediction")
    ap.add_argument("--stn", default="T14", help="Target MPC observatory code (default T14 = CFHT)")
    ap.add_argument("--soda-pid", default=None, help="Optional CFHT productID (e.g. 691633p) to download SODA cutout")
    ap.add_argument("--soda-radius", type=float, default=180.0, help="SODA cutout radius in arcseconds")
    ap.add_argument("--check-skybot", action="store_true", help="Query IMCCE SkyBoT at predicted coordinates")
    args = ap.parse_args()

    obs_map = parse_mpc80_file(args.input)
    if args.target not in obs_map:
        raise SystemExit(f"Target {args.target!r} not found in {args.input}. Available: {sorted(obs_map)[:10]}")
    obs = obs_map[args.target]

    dyn = JupDynamics()
    fit = dyn.fit_multi_opp(obs)
    if fit is None:
        raise SystemExit(f"Orbit fit failed for {args.target}")

    t_req = Time(args.mjd, format="mjd", scale="utc").tdb.jd
    t_lo = min(fit["t0_jd"], t_req - 2.0)
    t_hi = max(fit["t0_jd"], t_req + 2.0)
    ev = dyn.propagate(fit["t0_jd"], fit["y_fit"], t_lo, t_hi)

    ra, dec, dist = dyn.predict_radec(ev, args.mjd, args.stn)
    ra2, dec2, _ = dyn.predict_radec(ev, args.mjd + 1.0 / 24.0, args.stn)
    vra = ((ra2 - ra + 180.0) % 360.0 - 180.0) * math.cos(math.radians(dec)) * 3600.0
    vdec = (dec2 - dec) * 3600.0
    el = fit["elements"]

    print(f"Target: {args.target} ({len(obs)} obs, RMS_2D={fit['rms_2d']:.3f}\", a={el['a_mkm']:.3f} Mkm, e={el['e']:.3f}, i={el['i_deg']:.2f} deg)")
    print(f"Predicted at MJD {args.mjd:.5f} ({Time(args.mjd, format='mjd').iso[:19]} UTC, stn={args.stn}):")
    print(f"  RA  = {ra:.6f} deg   Dec = {dec:+.6f} deg   Delta = {dist:.5f} AU")
    print(f"  Rate: dRA*cosDec = {vra:+.3f}\"/hr, dDec = {vdec:+.3f}\"/hr")

    if args.soda_pid:
        out = download_cfht_soda_cutout(args.soda_pid, ra, dec, args.soda_radius, WORK_DIR / "soda_cutouts")
        print(f"Downloaded CADC SODA cutout -> {out}")

    if args.check_skybot:
        hits = query_skybot(args.mjd, ra, dec, radius_arcsec=60.0, observer="568")
        print(f"SkyBoT matches within 60\": {len(hits)}")
        for h in hits:
            print(" ", h)


if __name__ == "__main__":
    main()
