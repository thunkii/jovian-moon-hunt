#!/usr/bin/env python3
"""Stage 6: Build the Jupiter 3D explorer and polar orbital atlas."""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ORBITS_DIR, VIZ_DIR


def build_compact_payload(jmrd_path, known_path, atlas_path=ORBITS_DIR / "viewer_atlas.json"):
    jm = json.loads(Path(jmrd_path).read_text())
    km = json.loads(Path(known_path).read_text())
    atlas = json.loads(Path(atlas_path).read_text())
    if atlas["epoch_jdtdb"] != 2460676.5 or atlas["span_years"] != 1000:
        raise ValueError("Expected 2025-01-01 TDB elements and 1000-year means")

    def compact(x, candidate):
        name = x["name"]
        fit = None if candidate else atlas["known_refits"].get(name)
        if not candidate and x["epoch_jdtdb"] != atlas["epoch_jdtdb"]:
            raise ValueError(f"Inconsistent element epoch for {name}")
        # Use the entire fitted ellipse, including phase and period. Keep the
        # Horizons catalog untouched for other pipelines and family assignments.
        orbit = fit or x
        row = {
            "n": name, "g": x["group"], "j": int(candidate), "my": int(x.get("multi_year", True)),
            "a": orbit["a_mkm"], "e": orbit["e"], "i": orbit["i_deg"],
            "om": orbit["om_deg"], "w": orbit["w_deg"], "M": orbit["M_deg"], "P": orbit["P_days"],
        }
        # Observation coverage does not imply that we fitted the displayed orbit.
        meta = orbit if candidate or fit else atlas.get("known_metadata", {}).get(name)
        if meta:
            span = f"{meta['date_start']} to {meta['date_end']}" if meta["date_start"] else None
            row.update(arc=meta["arc_days"], nobs=meta["n_obs"], opp=meta.get("n_opp"),
                       rms=meta.get("rms_2d_arcsec"), H=meta.get("H_V"), span=span,
                       ep=orbit.get("epoch_fit", "2025-01-01"))
        if fit:
            row["fit"] = fit["kind"]
        if x.get("radius_km"):
            row["r"] = x["radius_km"]
        if x.get("merged_from"):
            row["alias"] = x["merged_from"]
        if x.get("fixed_e") is not None:
            row["fixed_e"] = x["fixed_e"]
        if x.get("note"):
            row["note"] = x["note"]
        mean = atlas["means"].get(name)
        if mean and row["my"]:
            row["mean"] = dict(a=mean["a_mean_mkm"], e=mean["e_mean"], i=mean["i_ecl_mean_deg"],
                               jorb=mean["i_jorb_mean_deg"], P=mean["P_mean_days"])
            row["diameter"] = mean["diameter_km"]
            if mean.get("subgroup"):
                row["sg"] = mean["subgroup"]
        elif x.get("radius_km"):
            row["diameter"] = round(2 * x["radius_km"], 1)
        else:
            # Single oppositions have photometry but no integrated mean elements.
            # Older supplements stored just the two known single-opposition magnitudes.
            hv = row.get("H", atlas.get("single_opp_H_V", {}).get(name))
            if hv is not None:
                row["diameter"] = round(1329 / 0.04**0.5 * 10**(-hv / 5), 2)
        return row

    def compact_extra(x):
        name = x["name"]
        span = f"{x['date_start']} to {x['date_end']}" if x.get("date_start") else None
        row = {
            "n": name, "g": x["group"], "j": 0, "x": 1, "my": 1,
            "a": x["a_mkm"], "e": x["e"], "i": x["i_deg"],
            "om": x["om_deg"], "w": x["w_deg"], "M": x["M_deg"], "P": x["P_days"],
            "arc": x["arc_days"], "nobs": x["n_obs"], "opp": x["n_opp"],
            "rms": x["rms_2d_arcsec"], "H": x["H_V"], "span": span, "ep": "2025-01-01",
        }
        alias_parts = [x["public_id"]] if x.get("public_id") else []
        alias_parts += [a for a in x.get("aliases", []) if a != name and a not in alias_parts]
        if alias_parts:
            row["alias"] = ", ".join(alias_parts)
        if x.get("note"):
            row["note"] = x["note"]
        mean = atlas["means"].get(name)
        if mean:
            row["mean"] = dict(a=mean["a_mean_mkm"], e=mean["e_mean"], i=mean["i_ecl_mean_deg"],
                               jorb=mean["i_jorb_mean_deg"], P=mean["P_mean_days"])
            row["diameter"] = mean["diameter_km"]
            if mean.get("subgroup"):
                row["sg"] = mean["subgroup"]
        elif x.get("H_V") is not None:
            row["diameter"] = round(1329 / 0.04**0.5 * 10**(-x["H_V"] / 5), 2)
        return row

    extra = [compact_extra(x) for x in atlas.get("extra_moons", [])]
    # The supplement supplies values, never additional known/JMRD objects.
    return {"jmrd": [compact(x, True) for x in jm], "extra": extra, "known": [compact(x, False) for x in km]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jmrd", default=str(ORBITS_DIR / "jmrd_orbits.json"))
    ap.add_argument("--known", default=str(ORBITS_DIR / "known_moons_elements.json"))
    ap.add_argument("--atlas", default=str(ORBITS_DIR / "viewer_atlas.json"))
    ap.add_argument("--template", default=str(VIZ_DIR / "template_3d.html"))
    ap.add_argument("--output", default=str(VIZ_DIR / "jupiter_jmrd_3d_orbits.html"))
    args = ap.parse_args()

    payload = build_compact_payload(args.jmrd, args.known, args.atlas)
    tpl = Path(args.template).read_text(encoding="utf-8")
    n_j = len(payload["jmrd"])
    n_x = len(payload["extra"])
    n_k = len(payload["known"])
    n_multi = sum(row["my"] for row in payload["jmrd"])
    html = (
        tpl.replace("__MOONS_DATA__", json.dumps(payload, separators=(",", ":")))
        .replace("__ATLAS_JS__", (VIZ_DIR / "orbital_atlas.js").read_text(encoding="utf-8"))
        .replace("__N_REFITS__", str(sum("fit" in m for m in payload["known"])))
        .replace("__N_JMRD__", str(n_j))
        .replace("__N_EXTRA__", str(n_x))
        .replace("__N_MULTI__", str(n_multi))
        .replace("__N_SINGLE__", str(n_j - n_multi))
        .replace("__N_KNOWN__", str(n_k))
        .replace("__N_TOTAL__", str(n_j + n_x + n_k))
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"Built {out} ({len(html):,} bytes; {n_j} JMRD + {n_x} other public + {n_k} known = {n_j + n_x + n_k} moons)")


if __name__ == "__main__":
    main()
