#!/usr/bin/env python3
"""Fit bound Jovian orbits to proposed MPC80 linkages grouped by designation."""
import argparse
import csv
import json
import sys
from pathlib import Path

from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ASTROMETRY_DIR, ORBITS_DIR, WORK_DIR
from jovian_moons.dynamics import EPOCH_COMMON_JD, JupDynamics, classify_group
from jovian_moons.linkage import Linker
from jovian_moons.mpc import parse_mpc80_file, split_oppositions
from jovian_moons.photometry import estimate_H_V

DEFAULT_INPUTS = [ASTROMETRY_DIR / name for name in (
    "jmrd_all_combined.txt", "jmrd_252_extended.txt", "additional_moon_links.txt",
)]


def load_dispositions():
    with (ORBITS_DIR / "jmrd_dispositions.csv").open(encoding="utf-8", newline="") as f:
        return {row["designation"]: row for row in csv.DictReader(f)}


def load_observations(paths):
    """Combine named arcs without giving repeated measurements extra weight."""
    merged = {}
    for path in paths:
        catalog = parse_mpc80_file(path)
        lines = path.read_text(encoding="utf-8").splitlines()
        expected = sum(bool(line.strip()) and not line.lstrip().startswith("#") for line in lines)
        if not catalog or sum(map(len, catalog.values())) != expected:
            raise ValueError(f"Empty or malformed MPC80 input: {path}")
        for name, observations in catalog.items():
            visits = merged.setdefault(name, {})
            for obs in observations:
                key = obs["mjd"], obs["stn"]
                prev = visits.get(key)
                if prev is not None and (prev["ra"], prev["dec"]) != (obs["ra"], obs["dec"]):
                    raise ValueError(f"Conflicting astrometry for {name} at {key} in {path}")
                if prev is None or prev["mag"] is None:
                    visits[key] = obs
    return {name: [visits[key] for key in sorted(visits)] for name, visits in merged.items()}


def fit_and_summarize(dyn, des, obs_list, fixed_e=None):
    if fixed_e is None:
        fit = dyn.fit_multi_opp(obs_list)
    else:
        fit = Linker(dyn, split_oppositions(obs_list)).fit_fixed_e(fixed_e)
    if fit is None:
        return None
    arc = obs_list[-1]["mjd"] - obs_list[0]["mjd"]
    el_fit = fit["elements"]
    t0_jd = fit["t0_jd"]
    n_opp = len(split_oppositions(obs_list))
    is_multi = n_opp > 1

    if is_multi:
        # The multi-opposition corrector fits directly at the shared epoch.
        el_2025 = el_fit
    else:
        el_2025 = dict(el_fit)
        if el_fit["P_days"] > 0:
            dM = 360.0 * (EPOCH_COMMON_JD - t0_jd) / el_fit["P_days"]
            el_2025["M_deg"] = float((el_fit["M_deg"] + dM) % 360.0)

    H_val = estimate_H_V(dyn, obs_list)
    grp = classify_group(el_2025["a_mkm"], el_2025["e"], el_2025["i_deg"], des)
    rec = {
        "name": des,
        "is_jmrd": True,
        "multi_year": is_multi,
        "group": grp,
        "n_obs": len(obs_list),
        "n_opp": n_opp,
        "arc_days": round(float(arc), 1),
        "date_start": Time(obs_list[0]["mjd"], format="mjd").iso[:10],
        "date_end": Time(obs_list[-1]["mjd"], format="mjd").iso[:10],
        "rms_2d_arcsec": round(float(fit["rms_2d"]), 3),
        "rms_1d_arcsec": round(float(fit["rms_1d"]), 3),
        "max_res_arcsec": round(float(fit["max_res"]), 3),
        "H_V": round(H_val, 2) if H_val is not None else None,
        "epoch_fit": Time(t0_jd, format="jd", scale="tdb").iso[:10],
        "epoch_common": "2025-01-01",
        "a_mkm": round(el_2025["a_mkm"], 4),
        "e": round(el_2025["e"], 4),
        "i_deg": round(el_2025["i_deg"], 2),
        "om_deg": round(el_2025["om_deg"], 2),
        "w_deg": round(el_2025["w_deg"], 2),
        "M_deg": round(el_2025["M_deg"], 2),
        "q_mkm": round(el_2025["q_mkm"], 3),
        "Q_mkm": round(el_2025["Q_mkm"], 3),
        "P_days": round(el_2025["P_days"], 1),
        "fit_elements": {
            "a_mkm": round(el_fit["a_mkm"], 4),
            "e": round(el_fit["e"], 4),
            "i_deg": round(el_fit["i_deg"], 2),
            "om_deg": round(el_fit["om_deg"], 2),
            "w_deg": round(el_fit["w_deg"], 2),
            "M_deg": round(el_fit["M_deg"], 2),
            "P_days": round(el_fit["P_days"], 1),
        },
    }
    if fixed_e is not None:
        rec["fixed_e"] = fixed_e
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", action="append", type=Path, metavar="MPC80",
                    help="Repeat to combine custom catalogs instead of the curated JMRD inputs.")
    ap.add_argument("--min-arc", type=float, help="Minimum days (default: curated list, or 14 with --input)")
    ap.add_argument("--target", default=None, help="Fit only a single named designation (e.g. JMRD252)")
    ap.add_argument("--out-json", type=Path, help="Output JSON path")
    ap.add_argument("--out-csv", type=Path, help="Output CSV path")
    args = ap.parse_args()

    dyn = JupDynamics()
    paths = args.input or DEFAULT_INPUTS
    try:
        all_obs = load_observations(paths)
        dispositions = {} if args.input else load_dispositions()
    except (ValueError, OSError) as exc:
        ap.error(str(exc))

    # Known-moon IDs are metadata, not alternative JMRD targets in the input.
    aliases = {k: v["alias_of"] for k, v in dispositions.items() if v["status"] == "alias"}
    if args.target:
        names = [aliases.get(args.target, args.target)]
    elif args.input:
        names = sorted(all_obs)
    else:
        names = [k for k, row in dispositions.items() if row["status"] in ("long-arc", "single-opposition")]
    targets = []
    min_arc = args.min_arc if args.min_arc is not None else (14 if args.input else 0)
    for des in names:
        if des not in all_obs:
            ap.error(f"Target {des} not found")
        arr = all_obs[des]
        arc = arr[-1]["mjd"] - arr[0]["mjd"]
        if arc >= min_arc or args.target:
            targets.append((des, arr, arc))
    targets.sort(key=lambda x: -x[2])

    if not targets:
        ap.error(f"Target {args.target} not found" if args.target else "No objects pass --min-arc")
    print(f"Fitting N-body orbits for {len(targets)} object(s) from {', '.join(map(str, paths))}...")
    records = []
    for des, arr, arc in targets:
        print(f"==> {des:10s} (n={len(arr):2d}, arc={arc:7.1f}d) ...", flush=True)
        try:
            info = dispositions.get(des, {})
            fixed_e = float(info["fixed_e"]) if info.get("fixed_e") else None
            rec = fit_and_summarize(dyn, des, arr, fixed_e)
        except ValueError as exc:
            ap.error(f"{des}: {exc}")
        if rec is None:
            print(f"    FAILED: {des}: no acceptable bound orbit for the full arc")
            continue
        if info.get("group"):
            status = "long-arc" if rec["multi_year"] else "single-opposition"
            if info["status"] != status or info["group"] != rec["group"]:
                ap.error(f"{des} fit disagrees with the catalog disposition; review before publishing")
        if info.get("note"):
            rec["note"] = info["note"]
        for alias, canonical in aliases.items():
            if canonical == des:
                rec["merged_from"] = alias
        records.append(rec)
        print(
            f"    OK opp={rec['n_opp']} rms2d={rec['rms_2d_arcsec']:.3f}\" (1d={rec['rms_1d_arcsec']:.3f}\")  "
            f"max={rec['max_res_arcsec']:.3f}\"  a={rec['a_mkm']:.3f} Mkm  e={rec['e']:.3f}  i={rec['i_deg']:.2f} deg  "
            f"P={rec['P_days']:.1f}d  H={rec['H_V']}  [{rec['group']}]"
            + (f" (fixed e={fixed_e})" if fixed_e is not None else ""),
            flush=True,
        )

    if len(records) != len(targets):
        raise SystemExit(f"{len(targets) - len(records)} fit(s) failed; no outputs replaced")
    if not args.out_json and not args.out_csv:
        if args.target:
            return
        # Never overwrite the published catalog with an experimental input.
        base = (WORK_DIR / "fit_orbits" if args.input or args.min_arc is not None
                else ORBITS_DIR / "jmrd_orbits")
        args.out_json, args.out_csv = base.with_suffix(".json"), base.with_suffix(".csv")
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
        print(f"Saved {len(records)} fitted orbits to {args.out_json}")
    if not args.out_csv:
        return

    cols = [
        "name", "group", "multi_year", "n_obs", "n_opp", "arc_days", "date_start", "date_end",
        "rms_2d_arcsec", "rms_1d_arcsec", "max_res_arcsec", "H_V",
        "a_mkm", "e", "i_deg", "om_deg", "w_deg", "M_deg", "q_mkm", "Q_mkm", "P_days",
        "epoch_common", "epoch_fit", "fixed_e", "merged_from", "note",
    ]
    out_csv = args.out_csv
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    print(f"Saved {len(records)} fitted orbits to {out_csv}")


if __name__ == "__main__":
    main()
