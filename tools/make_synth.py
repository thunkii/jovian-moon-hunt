#!/usr/bin/env python3
"""Generate geocentric MPC80 positions for initializing proposed Jovian linkages in Find_Orb."""
import argparse
import json
import math
import re
import sys
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jovian_moons import JupDynamics, format_mpc80_line, parse_mpc80_file, split_oppositions
from jovian_moons.dynamics import EPOCH_COMMON_JD, ROT_EQ_TO_ECL

MJD_ZERO = date(1858, 11, 17)
ANCHORS = (date(2024, 12, 29), date(2025, 1, 1), date(2025, 1, 4))
WARNING = "Initialization only. Synth does not set zero weight. Never submit synthetic positions."


def read_linkages(text, target=None, link_as=None):
    """Keep original columns and flags. Only combine different IDs on explicit request."""
    lines = defaultdict(list)
    for i, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        name = line[:12].strip()
        if target and name != target:
            continue
        if line[72:77].strip().lower() == "synth":
            raise ValueError(f"Line {i}: synthetic input; supply observed-only positions")
        if (not name or len(line) != 80 or not line.isascii() or not line.isprintable()
                or line[14] != "C" or line[44] not in "+-" or not line[77:].isalnum()):
            raise ValueError(f"Line {i}: expected an 80-column optical C record")
        if link_as:
            name = link_as
            line = f"{name:>12}" + line[12:]
        if name != name.strip() or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_. -]{0,11}", name):
            raise ValueError(f"Invalid local designation: {name!r}")
        lines[name].append(line)
    if not lines:
        raise ValueError("No matching MPC80 observations")

    # Reuse the repository parser, including for stdin and explicitly relabelled rows.
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "observed.mpc"
        path.write_text("".join(l + "\n" for group in lines.values() for l in group), encoding="ascii")
        catalog = parse_mpc80_file(path)
    for name, raw in lines.items():
        obs = catalog.get(name, [])
        if len(obs) != len(raw):
            raise ValueError(f"{name}: malformed astrometry; refusing to skip rows")
        if len({(o["stn"], o["mjd"]) for o in obs}) != len(obs):
            raise ValueError(f"{name}: duplicate station/time")
        if len(split_oppositions(obs)) < 2:
            raise ValueError(f"{name}: need at least two oppositions (>120 days apart)")
    return catalog, lines


def prediction_days(obs, dates, pad):
    if dates:
        return sorted({(d - MJD_ZERO).days for d in dates})
    days = {(d - MJD_ZERO).days for d in ANCHORS}
    for group in split_oppositions(obs):
        days.add(math.floor(group[0]["mjd"]) - pad)
        days.add(math.ceil(group[-1]["mjd"]) + pad)
    return sorted(days)


def generate(dyn, name, obs, days):
    # DOP853 integrates one extra day at each end; never extrapolate the ephemeris.
    times = Time([o["mjd"] for o in obs] + days, format="mjd", scale="utc").tdb.jd
    lo, hi = dyn.sp_jup.x[[0, -1]]
    if times.min() - 1 < lo or times.max() + 1 > hi:
        first, last = Time([lo + 1, hi - 1], format="jd", scale="tdb").utc.iso
        raise ValueError(f"{name}: observation or prediction outside {first} to {last} UTC; "
                         "try --date or reduce --pad-days")
    fit = dyn.fit_multi_opp(obs)
    if fit is None or not fit["elements"]["bound"]:
        raise ValueError(f"{name}: no acceptable bound fit to the supplied observations")
    epoch, y = fit["t0_jd"], fit["y_fit"]
    if epoch != EPOCH_COMMON_JD:
        raise ValueError(f"{name}: expected the common 2025 fit epoch")
    ev = dyn.propagate(epoch, y, times.min(), times.max(), rtol=1e-12, atol=1e-14)
    # Validate the actual trajectory used for the predictions, before adding model rows.
    errors = []
    for o in obs:
        ra, dec, _ = dyn.predict_radec(ev, o["mjd"], o["stn"])
        east = math.remainder(o["ra"] - ra, 360) * math.cos(math.radians(o["dec"]))
        errors.append(3600 * math.hypot(east, o["dec"] - dec))
    rms = math.sqrt(np.mean(np.square(errors)))
    if not (rms <= 1 and max(errors) <= 3):
        raise ValueError(f"{name}: propagated fit failed residual check (RMS {rms:.3f} arcsec)")
    synthetic = []
    for day in days:
        ra, dec, dist = dyn.predict_radec(ev, day, "500")
        if not np.isfinite([ra, dec, dist]).all() or not 3 < dist < 8:
            raise ValueError(f"{name}: invalid prediction at MJD {day}")
        line = format_mpc80_line(name, day, ra, dec, mag=None, cat=" ", stn="500")
        synthetic.append(line[:72] + "Synth500")

    # Convert the common-epoch Jovian ICRF state to a heliocentric ecliptic seed.
    jup_sun = np.array([dyn.sp_jup(epoch, k) - dyn.sp_sun(epoch, k) for k in (0, 1)])
    seed = ((jup_sun + y.reshape(2, 3)) @ ROT_EQ_TO_ECL.T).ravel()
    report = dict(warning=WARNING, name=name, observed=len(obs), synthetic=len(days),
                  dates_utc=[str(MJD_ZERO + timedelta(days=d)) for d in days],
                  observed_rms_arcsec=rms, observed_peak_arcsec=max(errors), epoch_jd_tdb=epoch,
                  jovian_icrf_au_au_day=y.tolist(), elements=fit["elements"],
                  find_orb_seed="-v2025jan1," + ",".join(map(str, seed)) + ",TDB")
    return synthetic, report


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, epilog=(
        "Default: bracket each apparition by seven days and add 2024-12-29, 2025-01-01 and 2025-01-04. " + WARNING
    ))
    ap.add_argument("input", help="observed-only MPC80 file, or - for stdin; one fit per designation")
    ap.add_argument("-o", "--out", type=Path, default=Path("synth"), help="new output directory (default: synth)")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--target", help="use only this designation")
    group.add_argument("--link-as", help="combine ALL input rows under one local designation (max 12 chars)")
    dates = ap.add_mutually_exclusive_group()
    dates.add_argument("--date", type=date.fromisoformat, action="append", metavar="YYYY-MM-DD",
                       help="predict only on this UTC date at midnight; repeat for more dates")
    dates.add_argument("--pad-days", type=int, default=7, help="days outside each apparition (default: 7)")
    ap.add_argument("--obscodes", type=Path, help="alternative MPC station JSON table")
    args = ap.parse_args(argv)
    if args.pad_days < 0:
        ap.error("--pad-days cannot be negative")
    if args.out.exists():
        ap.error(f"{args.out} already exists; choose a new output directory")
    try:
        text = sys.stdin.read() if args.input == "-" else Path(args.input).read_text(encoding="utf-8-sig")
        catalog, lines = read_linkages(text, args.target, args.link_as)
        dyn = JupDynamics(obscodes_json=args.obscodes)
        dyn.obscodes["500"] = dict(lon_deg=0., rcos=0., rsin=0.)
        print(WARNING, file=sys.stderr)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.out.parent) as tmp:
            for name, obs in catalog.items():
                days = prediction_days(obs, args.date, args.pad_days)
                synth, report = generate(dyn, name, obs, days)
                folder = Path(tmp) / name
                folder.mkdir()
                for kind, records in (("observed", lines[name]), ("synthetic", synth), ("mixed", lines[name] + synth)):
                    ordered = sorted(records, key=lambda row: row[15:32])
                    (folder / f"{name}_{kind}.mpc").write_bytes(("\n".join(ordered) + "\n").encode("ascii"))
                (folder / "fit.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
                commands = [f'fo "{name}_{kind}.mpc" {report["find_orb_seed"]}' for kind in ("mixed", "observed")]
                (folder / "Find_Orb.txt").write_text("\n".join(commands) + "\n", encoding="ascii")
                print(f"{name}: {len(obs)} observed, {len(synth)} synthetic; "
                      f"observed-only 2D RMS {report['observed_rms_arcsec']:.4f} arcsec")
            Path(tmp).rename(args.out)
        print(f"Wrote {args.out.resolve()}")
    except (OSError, ValueError, OverflowError) as exc:
        ap.error(str(exc))


if __name__ == "__main__":
    main()
