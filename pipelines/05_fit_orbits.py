#!/usr/bin/env python3
"""Stage 5: Fit full 25-year N-body Jovicentric orbits for all moons with arc >= min-arc days."""
import argparse
import csv
import json
import sys
from pathlib import Path
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ASTROMETRY_DIR, ORBITS_DIR
from jovian_moons.dynamics import EPOCH_COMMON_JD, JupDynamics, classify_group
from jovian_moons.mpc import parse_mpc80_file
from jovian_moons.photometry import estimate_H_V


def fit_and_summarize(dyn, des, obs_list, merged_note=None):
    fit = dyn.fit_multi_opp(obs_list)
    if fit is None:
        return None
    arc = obs_list[-1]["mjd"] - obs_list[0]["mjd"]
    el_fit = fit["elements"]
    t0_jd = fit["t0_jd"]
    is_multi = arc >= 100.0

    if is_multi:
        st_2025 = dyn.propagate_to_times(t0_jd, fit["y_fit"], [EPOCH_COMMON_JD])[EPOCH_COMMON_JD]
        el_2025 = dyn.state_to_elements(st_2025[:3], st_2025[3:])
        if not el_2025["bound"]:
            el_2025 = dict(el_fit)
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
    if merged_note:
        rec["merged_from"] = merged_note
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", default=str(ASTROMETRY_DIR / "jmrd_all_combined.txt"), help="Input MPC 80-col file")
    ap.add_argument("--min-arc", type=float, default=14.0, help="Minimum observational arc in days")
    ap.add_argument("--target", default=None, help="Fit only a single named designation (e.g. JMRD252)")
    ap.add_argument("--out-json", default=str(ORBITS_DIR / "jmrd_16_orbits.json"), help="Output JSON path")
    ap.add_argument("--out-csv", default=str(ORBITS_DIR / "jmrd_16_orbits.csv"), help="Output CSV path")
    args = ap.parse_args()

    dyn = JupDynamics()
    all_obs = parse_mpc80_file(args.input)

    targets = []
    for des, arr in sorted(all_obs.items()):
        if args.target and des != args.target:
            continue
        arc = arr[-1]["mjd"] - arr[0]["mjd"]
        if arc >= args.min_arc or args.target == des:
            targets.append((des, arr, arc))
    targets.sort(key=lambda x: -x[2])

    print(f"Fitting N-body orbits for {len(targets)} object(s) from {args.input}...")
    records = []
    for des, arr, arc in targets:
        print(f"==> {des:10s} (n={len(arr):2d}, arc={arc:7.1f}d) ...", flush=True)
        rec = fit_and_summarize(dyn, des, arr)
        if rec is None:
            print(f"    FAILED: {des}")
            continue
        records.append(rec)
        print(
            f"    OK rms2d={rec['rms_2d_arcsec']:.3f}\" (1d={rec['rms_1d_arcsec']:.3f}\")  "
            f"a={rec['a_mkm']:.3f} Mkm  e={rec['e']:.3f}  i={rec['i_deg']:.2f} deg  "
            f"P={rec['P_days']:.1f}d  H={rec['H_V']}  [{rec['group']}]",
            flush=True,
        )

    if args.target:
        return

    out_json = Path(args.out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(records, indent=2))

    cols = [
        "name", "group", "multi_year", "n_obs", "arc_days", "date_start", "date_end",
        "rms_2d_arcsec", "rms_1d_arcsec", "max_res_arcsec", "H_V",
        "a_mkm", "e", "i_deg", "om_deg", "w_deg", "M_deg", "q_mkm", "Q_mkm", "P_days",
        "epoch_common", "epoch_fit",
    ]
    out_csv = Path(args.out_csv)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(records)
    print(f"\nSaved {len(records)} fitted orbits to {out_json} and {out_csv}")


if __name__ == "__main__":
    main()
