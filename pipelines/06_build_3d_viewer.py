#!/usr/bin/env python3
"""Stage 6: Build the self-contained interactive HTML5 3D orbital visualization
combining fitted JMRD moons and known Jovian moons."""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ORBITS_DIR, VIZ_DIR


def build_compact_payload(jmrd_path, known_path):
    jm = json.loads(Path(jmrd_path).read_text())
    km = json.loads(Path(known_path).read_text())

    jm_compact = []
    for x in jm:
        row = {
            "n": x["name"], "g": x["group"], "j": 1, "my": 1 if x.get("multi_year") else 0,
            "a": round(x["a_mkm"], 3), "e": round(x["e"], 4), "i": round(x["i_deg"], 2),
            "om": round(x["om_deg"], 2), "w": round(x["w_deg"], 2), "M": round(x["M_deg"], 2),
            "P": round(x["P_days"], 1), "arc": x["arc_days"], "nobs": x["n_obs"],
            "rms": x["rms_2d_arcsec"], "H": x.get("H_V"),
            "span": f"{x['date_start']} to {x['date_end']}", "ep": x["epoch_fit"],
        }
        if "n_opp" in x:
            row["opp"] = x["n_opp"]
        if x.get("merged_from"):
            row["alias"] = x["merged_from"]
        if x.get("fixed_e") is not None:
            row["fixed_e"] = x["fixed_e"]
        if x.get("note"):
            row["note"] = x["note"]
        jm_compact.append(row)

    km_compact = []
    for x in km:
        row = {
            "n": x["name"], "g": x["group"], "j": 0, "my": 1,
            "a": round(x["a_mkm"], 3), "e": round(x["e"], 4), "i": round(x["i_deg"], 2),
            "om": round(x["om_deg"], 2), "w": round(x["w_deg"], 2), "M": round(x["M_deg"], 2),
            "P": round(x["P_days"], 1),
        }
        if x.get("radius_km"):
            row["r"] = round(x["radius_km"], 1)
        km_compact.append(row)

    return {"jmrd": jm_compact, "known": km_compact}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jmrd", default=str(ORBITS_DIR / "jmrd_orbits.json"))
    ap.add_argument("--known", default=str(ORBITS_DIR / "known_moons_elements.json"))
    ap.add_argument("--template", default=str(VIZ_DIR / "template_3d.html"))
    ap.add_argument("--output", default=str(VIZ_DIR / "jupiter_jmrd_3d_orbits.html"))
    args = ap.parse_args()

    payload = build_compact_payload(args.jmrd, args.known)
    tpl = Path(args.template).read_text(encoding="utf-8")
    n_j = len(payload["jmrd"])
    n_k = len(payload["known"])
    n_multi = sum(row["my"] for row in payload["jmrd"])
    html = (
        tpl.replace("__MOONS_DATA__", json.dumps(payload, separators=(",", ":")))
        .replace("__N_JMRD__", str(n_j))
        .replace("__N_MULTI__", str(n_multi))
        .replace("__N_SINGLE__", str(n_j - n_multi))
        .replace("__N_KNOWN__", str(n_k))
        .replace("__N_TOTAL__", str(n_j + n_k))
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"Built {out} ({len(html):,} bytes; {n_j} JMRD + {n_k} known = {n_j + n_k} moons)")


if __name__ == "__main__":
    main()
