#!/usr/bin/env python3
"""Stage 6: Build the Jupiter 3D explorer and polar orbital atlas."""
import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ORBITS_DIR, REPO_ROOT, VIZ_DIR

EXTRA_LINKS = {
    "as09c2b": [
        {"label": "Skydex (J. Mifflin)", "url": "https://skydex.org/jupiter-itf-2011-2026"},
        {"label": "MoonSearch MLJ01 (A. Sibilev)", "url": "https://sso.fullnode.pro/n-sats/mlj01/"},
    ],
    "j3c139b": [
        {"label": "Skydex (J. Mifflin)", "url": "https://skydex.org/jupiter-itf-2011-2026"},
    ],
    "j17E09a": [
        {"label": "Skydex (J. Mifflin)", "url": "https://skydex.org/jupiter-itf-2011-2026"},
    ],
    "j17W29a": [
        {"label": "Skydex (J. Mifflin)", "url": "https://skydex.org/jupiter-itf-2011-2026"},
    ],
    "K705622": [
        {"label": "Skydex (A. Sibilev)", "url": "https://skydex.org/jupiter-saturn-itf-2003-2026"},
        {"label": "MoonSearch J-B6419F", "url": "https://sso.fullnode.pro/n-sats/j-b6419f/"},
    ],
    "as07c2b": [
        {"label": "Skydex (A. Sibilev)", "url": "https://skydex.org/jupiter-saturn-itf-2003-2026"},
        {"label": "MoonSearch MLJ03", "url": "https://sso.fullnode.pro/n-sats/mlj03/"},
    ],
    "j17W59b": [
        {"label": "Skydex (A. Sibilev)", "url": "https://skydex.org/jupiter-irregulars-itf-2003-2026"},
        {"label": "MoonSearch J-FE07F9", "url": "https://sso.fullnode.pro/n-sats/j-fe07f9/"},
    ],
    "J0c6a": [
        {"label": "Skydex (A. Sibilev)", "url": "https://skydex.org/jupiter-irregulars-itf-2003-2026"},
        {"label": "MoonSearch JW-174BF7", "url": "https://sso.fullnode.pro/n-sats/jw-174bf7/"},
    ],
    "as03c1b": [
        {"label": "Skydex (A. Sibilev)", "url": "https://skydex.org/jupiter-irregulars-itf-2003-2026"},
        {"label": "MoonSearch J-A4CE1C", "url": "https://sso.fullnode.pro/n-sats/j-a4ce1c/"},
    ],
    "j005c3": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch JD-E853F0683D", "url": "https://sso.fullnode.pro/n-sats/jd-e853f0683d/"},
    ],
    "j4c1201": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch JW-2D4E47", "url": "https://sso.fullnode.pro/n-sats/jw-2d4e47/"},
    ],
    "j17E21a": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch JW-56EA46", "url": "https://sso.fullnode.pro/n-sats/jw-56ea46/"},
    ],
    "j4c3seb": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch J-C1C88A", "url": "https://sso.fullnode.pro/n-sats/j-c1c88a/"},
    ],
    "j1c0091": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch JD-30932A4A89-B", "url": "https://sso.fullnode.pro/n-sats/jd-30932a4a89-b/"},
    ],
    "as02c2b": [
        {"label": "Skydex (MoonSearch III)", "url": "https://skydex.org/moonsearch-iii-jupiter-2003-2026"},
        {"label": "MoonSearch J-F303DF", "url": "https://sso.fullnode.pro/n-sats/j-f303df/"},
    ],
    "j005c5": [
        {"label": "Skydex JML001 (M. Lee)", "url": "https://skydex.org/u1-jovian-link"},
    ],
    "S039419": [
        {"label": "Skydex (P. Friend)", "url": "https://skydex.org/jupiter-irregular-moon-candidate-2003-2011"},
    ],
    "j17E18b": [
        {"label": "MoonSearch MLJ05 (A. Sibilev)", "url": "https://sso.fullnode.pro/n-sats/mlj05/"},
    ],
    "j4c0041": [
        {"label": "MoonSearch JQ-6FCE8A2D18 (A. Sibilev)", "url": "https://sso.fullnode.pro/n-sats/jq-6fce8a2d18/"},
    ],
    "J4c8": [
        {"label": "MoonSearch JUL0005 (A. Sibilev)", "url": "https://sso.fullnode.pro/n-sats/jul0005/"},
    ],
    "jw8120c": [
        {"label": "Skydex (P. Friend)", "url": "https://skydex.org/jupiter-irregular-moon-candidate-2003-2018"},
    ],
}

JUPITER_PROVISIONALS = {
    "Metis": ["S/1979 J 3"],
    "Adrastea": ["S/1979 J 1"],
    "Thebe": ["S/1979 J 2"],
    "Callirrhoe": ["S/1999 J 1"],
    "Themisto": ["S/1975 J 1", "S/2000 J 1"],
    "Megaclite": ["S/2000 J 8"],
    "Taygete": ["S/2000 J 9"],
    "Chaldene": ["S/2000 J 10"],
    "Harpalyke": ["S/2000 J 5"],
    "Kalyke": ["S/2000 J 2"],
    "Iocaste": ["S/2000 J 3"],
    "Erinome": ["S/2000 J 4"],
    "Isonoe": ["S/2000 J 6"],
    "Praxidike": ["S/2000 J 7"],
    "Autonoe": ["S/2001 J 1"],
    "Thyone": ["S/2001 J 2"],
    "Hermippe": ["S/2001 J 3"],
    "Aitne": ["S/2001 J 11"],
    "Eurydome": ["S/2001 J 4"],
    "Euanthe": ["S/2001 J 7"],
    "Euporie": ["S/2001 J 10"],
    "Orthosie": ["S/2001 J 9"],
    "Sponde": ["S/2001 J 5"],
    "Kale": ["S/2001 J 8"],
    "Pasithee": ["S/2001 J 6"],
    "Hegemone": ["S/2003 J 8"],
    "Mneme": ["S/2003 J 21"],
    "Aoede": ["S/2003 J 7"],
    "Thelxinoe": ["S/2003 J 22"],
    "Arche": ["S/2002 J 1"],
    "Kallichore": ["S/2003 J 11"],
    "Helike": ["S/2003 J 6"],
    "Carpo": ["S/2003 J 20"],
    "Eukelade": ["S/2003 J 1"],
    "Cyllene": ["S/2003 J 13"],
    "Kore": ["S/2003 J 14"],
    "Herse": ["S/2003 J 17"],
    "Dia": ["S/2000 J 11"],
    "Eirene": ["S/2003 J 5"],
    "Philophrosyne": ["S/2003 J 15"],
    "Eupheme": ["S/2003 J 3"],
    "Valetudo": ["S/2016 J 2"],
    "Pandia": ["S/2017 J 4"],
    "Ersa": ["S/2018 J 1"],
}


def to_roman(n):
    vals = [
        (100, "C"), (90, "XC"), (50, "L"), (40, "XL"),
        (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I"),
    ]
    out = []
    for v, s in vals:
        while n >= v:
            out.append(s)
            n -= v
    return "".join(out)


def _merge_aliases(name, items):
    import re
    seen = {name.strip().lower()}
    out = []
    for raw in items:
        if not raw:
            continue
        for tok in re.split(r"\s*,\s*|\s+/\s+", str(raw)):
            t = tok.strip()
            if not t or "@" in t:
                continue
            if re.match(r"^(J\d{3}S|SK\d{2}J\d{2}0)$", t):
                continue
            k = t.lower()
            if k not in seen:
                seen.add(k)
                out.append(t)
    return ", ".join(out)


def build_compact_payload(jmrd_path, known_path, atlas_path=ORBITS_DIR / "viewer_atlas.json"):
    jm = json.loads(Path(jmrd_path).read_text())
    km = json.loads(Path(known_path).read_text())
    atlas = json.loads(Path(atlas_path).read_text())
    if atlas["epoch_jdtdb"] != 2460676.5 or atlas["span_years"] != 1000:
        raise ValueError("Expected 2025-01-01 TDB elements and 1000-year means")
    cat_aliases = {}
    reports = {}
    cat_path = REPO_ROOT / "catalog/multi_opp_moons_catalog.json"
    if cat_path.is_file():
        for cm in json.loads(cat_path.read_text(encoding="utf-8")).get("moons", []):
            if cm.get("external_updates"):
                reports[cm["name"]] = cm["external_updates"]
            if cm.get("aliases"):
                cat_aliases[cm["name"]] = cm["aliases"]

    def source_links(name):
        links = list(EXTRA_LINKS.get(name, ()))
        # Only legacy EMv aliases belong to the two December 2026 reports.
        new_ids = set()
        for report in reports.get(name, ()):
            new_ids.update(report["new_aliases"])
            if not any(link["url"] == report["url"] for link in links):
                links.append({"label": report["credit"], "url": report["url"]})
        emv = next((a for a in cat_aliases.get(name, ()) if a not in new_ids and re.fullmatch(r"EMv\d+", a)), None)
        if not emv:
            return links
        recoveries = {"EMv11", "EMv15", "EMv37", "EMv38", "EMv39", "EMv40",
                      "EMv41", "EMv47", "EMv60", "EMv61", "EMv64", "EMv67"}
        slug = "jupiter-twelve-moons-longer-paths" if emv in recoveries else "jupiter-forty-one-moon-candidates"
        url = f"https://skydex.org/{slug}"
        if not any(link["url"] == url for link in links):
            links.append({"label": "Skydex (E. M. Magvas)", "url": url})
        return links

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
        if candidate:
            if x.get("merged_from"):
                row["alias"] = x["merged_from"]
            desig_items = ([x["merged_from"]] if x.get("merged_from") else []) + cat_aliases.get(name, [])
            desig_str = _merge_aliases(name, desig_items)
            if desig_str and desig_str != row.get("alias"):
                row["desig"] = desig_str
        else:
            alias_items = []
            if x.get("cid"):
                cid = int(x["cid"])
                if 501 <= cid <= 599:
                    alias_items.append(f"Jupiter {to_roman(cid - 500)}")
            alias_items += JUPITER_PROVISIONALS.get(name, [])
            alias_items += cat_aliases.get(name, [])
            alias_str = _merge_aliases(name, alias_items)
            if alias_str:
                row["alias"] = alias_str
        if x.get("fixed_e") is not None:
            row["fixed_e"] = x["fixed_e"]
        links = source_links(name)
        if links:
            row["links"] = links
        if x.get("note"):
            note = x["note"]
            if links:
                note = re.sub(r"\s*See SOURCES\.md\.?\s*$", "", note)
            if note:
                row["note"] = note
        mean = atlas["means"].get(name)
        if mean and row["my"]:
            mean_row = dict(a=mean["a_mean_mkm"], e=mean["e_mean"], i=mean["i_ecl_mean_deg"],
                            jorb=mean["i_jorb_mean_deg"], P=mean["P_mean_days"])
            if mean.get("i_eq_mean_deg") is not None:
                mean_row["eq"] = mean["i_eq_mean_deg"]
            row["mean"] = mean_row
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
        alias_parts += list(x.get("aliases", []))
        alias_parts += cat_aliases.get(name, [])
        alias_str = _merge_aliases(name, alias_parts)
        if alias_str:
            row["alias"] = alias_str
        links = source_links(name)
        if links:
            row["links"] = links
        if x.get("note"):
            note = x["note"]
            if links:
                note = re.sub(r"\s*See SOURCES\.md\.?\s*$", "", note)
            if note:
                row["note"] = note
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
        tpl.replace("__ATLAS_JS__", (VIZ_DIR / "orbital_atlas.js").read_text(encoding="utf-8"))
        .replace("__N_REFITS__", str(sum("fit" in m for m in payload["known"])))
        .replace("__N_JMRD__", str(n_j))
        .replace("__N_EXTRA__", str(n_x))
        .replace("__N_MULTI__", str(n_multi))
        .replace("__N_SINGLE__", str(n_j - n_multi))
        .replace("__N_KNOWN__", str(n_k))
        .replace("__N_TOTAL__", str(n_j + n_x + n_k))
        .replace("__MOONS_DATA__", json.dumps(payload, separators=(",", ":")).replace("<", r"\u003c"))
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"Built {out} ({len(html):,} bytes; {n_j} JMRD + {n_x} other public + {n_k} known = {n_j + n_x + n_k} moons)")


if __name__ == "__main__":
    main()
