"""Render catalog products for a validated batch in a private staging directory."""
import csv
import json
import os
import re
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from jovian_moons.ades import convert_mpc80_file_to_ades_psv
from pipelines.build_ades_psv import target_specs

ANANKE_SUBGROUPS = ("Euporie", "Core Ananke", "Iocaste", "Hermippe")

CAT = "catalog/multi_opp_moons_catalog"
MEAN = "catalog/mean_elements_1000yr"
MASTER = "catalog/multi_opp_moons_astrometry.mpc"
EXTRA = "data/astrometry/extra_unpublished_moons.mpc"
UNC = "data/astrometry/ades_uncertainties.csv"
ATLAS = "data/orbits/viewer_atlas.json"
VIEW = "viz/jupiter_jmrd_3d_orbits.html"


def fmt_hv(v):
    return f"{v:.2f}" if v is not None else "—"


def fmt_diam(v):
    if v is None:
        return "—"
    if v >= 10.0:
        return f"{v:.1f}"
    return f"{v:.2f}"


def mean_markdown(out_j):
    records = out_j["moons"]
    conv_checks = out_j["convergence_checks"]
    grp_order = ["Inner", "Galilean", "Himalia", "Carpo", "Other Prograde", "Ananke", "Pasiphae", "Carme"]
    md = [
        f"# 1,000-Year Mean Orbital Elements — All `{len(records)}` Multi-Opposition Jovian Moons",
        "",
        f"- **Window:** `2025–3025` (`1,000 yr` from `2025-01-01 00:00 TDB`, `JD 2460676.5`). **All `{len(records)}/{len(records)}` moons survived bound.**",
        "- **Regular moons (`8`):** 4th-order Yoshida, `h=0.02 d` (`samp=2.0 d`), mutually gravitating Galileans + Jupiter `J2`/`J4` + solar tide.",
        f"- **Irregular moons (`{len(records) - 8}`):** 4th-order Yoshida, `h_out=2.0 d` (`samp=4.0 d`, `1 d` inside `12 Mkm`, `0.5 d` inside `7 Mkm`, `1/32 d` microsteps inside `4 Mkm`/near moon), Galilean quadrupole outside `12 Mkm`, explicit moving Ganymede + Callisto and Io/Europa quadrupole inside, Jupiter `J2`/`J4`, and full Sun + Saturn + Uranus + Neptune tides.",
        "- **Planes:** `i_jorb` = inclination to **Jupiter's instantaneous orbital plane** (standard for irregular moons); `i_ecl` = J2000 ecliptic; `i_eq` = Jupiter's equator (regular moons).",
        f"- **`H_V` & Diameter:** Regular moon `H_V` from JPL SSD; irregular moon `H_V` from a supplied estimate or median IAU H–G (`G=0.15`) V-band absolute magnitude from observations (`SatObs.txt.gz` / JMRD / extended / unpublished). Diameters = `2 * radius_km` for the `16` moons with measured radii in `data/orbits/known_moons_elements.json`, and `D = (1329 / sqrt(0.04)) * 10^(-H_V/5)` km (assumed `p_V = 0.04`) for the remaining `{len(records) - 16}` irregular moons.",
        "",
        "## Convergence Check (`h_out=2.0 d` vs `1.0 d`, `1,000 yr`)",
        "",
        "| Moon | `|Δ<a>|` (Mkm) | `|Δ<e>|` | `|Δ<i_jorb>|` (°) |",
        "|---|---:|---:|---:|",
    ]
    for cc in conv_checks:
        md.append(f"| `{cc['name']}` | {cc['da_mkm']:.6f} | {cc['de']:.6f} | {cc['di_jorb_deg']:.4f} |")

    md += [
        "",
        "## Family Summary",
        "",
        "| Family | Count | `<a>` range (Mkm) | `<e>` range | `<i_jorb>` range (°) | `H_V` range | `D` range (km) |",
        "|---|---:|---|---|---|---|---|",
    ]

    def summary(gname, gm):
        md.append(
            f"| {gname} | {len(gm)} | "
            f"{min(r['a_mean_mkm'] for r in gm):.3f}–{max(r['a_mean_mkm'] for r in gm):.3f} | "
            f"{min(r['e_mean'] for r in gm):.4f}–{max(r['e_mean'] for r in gm):.4f} | "
            f"{min(r['i_jorb_mean_deg'] for r in gm):.2f}–{max(r['i_jorb_mean_deg'] for r in gm):.2f} | "
            f"{min(r['H_V'] for r in gm):.2f}–{max(r['H_V'] for r in gm):.2f} | "
            f"{fmt_diam(min(r['diameter_km'] for r in gm))}–{fmt_diam(max(r['diameter_km'] for r in gm))} |"
        )

    for gname in grp_order:
        gm = [r for r in records if r["group"] == gname]
        if not gm:
            continue
        summary(gname, gm)
        if gname == "Ananke":
            for sg_name in ANANKE_SUBGROUPS:
                sm = [r for r in gm if r.get("subgroup") == sg_name]
                if sm:
                    summary(f"↳ {sg_name}", sm)

    for gname in grp_order:
        gm = [r for r in records if r["group"] == gname]
        if not gm:
            continue
        md += ["", f"## {gname} (`{len(gm)}`)"]
        if gname in ("Inner", "Galilean"):
            md += [
                "",
                "| Moon | `H_V` | `D` (km) | `<a>` (Mkm) | `<P>` (d) | `<e>` (`min–max`) | `<i_eq>` (°) | `<i_jorb>` (°) | `<i_ecl>` (°) | `q_min`–`Q_max` (Mkm) |",
                "|---|---:|---:|---:|---:|---|---:|---:|---:|---|",
            ]
            for r in gm:
                md.append(
                    f"| `{r['name']}` | {fmt_hv(r['H_V'])} | {fmt_diam(r['diameter_km'])} | "
                    f"{r['a_mean_mkm']:.5f} | {r['P_mean_days']:.4f} | "
                    f"{r['e_mean']:.5f} ({r['e_min']:.5f}–{r['e_max']:.5f}) | "
                    f"{r['i_eq_mean_deg']:.3f} | {r['i_jorb_mean_deg']:.3f} | {r['i_ecl_mean_deg']:.3f} | "
                    f"{r['q_min_mkm']:.5f}–{r['Q_max_mkm']:.5f} |"
                )
        elif gname == "Ananke":
            md += [
                "",
                "| Moon | Src | Subgroup | `H_V` | `D` (km) | `<a>` (Mkm) | `<P>` (d) | `<e>` (`min–max`) | `<i_jorb>` (`min–max`) | `<i_ecl>` | `q_min`–`Q_max` | `P_node` (yr) | `P_peri` (yr) | `lib` |",
                "|---|---|---|---:|---:|---:|---:|---|---|---:|---|---:|---:|---:|",
            ]
        else:
            md += [
                "",
                "| Moon | Src | `H_V` | `D` (km) | `<a>` (Mkm) | `<P>` (d) | `<e>` (`min–max`) | `<i_jorb>` (`min–max`) | `<i_ecl>` | `q_min`–`Q_max` | `P_node` (yr) | `P_peri` (yr) | `lib` |",
                "|---|---|---:|---:|---:|---:|---|---|---:|---|---:|---:|---:|",
            ]
        if gname not in ("Inner", "Galilean"):
            for r in gm:
                sg = (r.get("subgroup") or "—") + " | " if gname == "Ananke" else ""
                src_tag = {
                    "published": "pub",
                    "published_extended": "pub*",
                    "jmrd": "JMRD",
                    "extra_unpublished": "unpub",
                    "extra_unpublished_extended": "unpub*",
                }.get(r["source"], r["source"])
                pn = f"{r['P_node_yr']:.0f}" if r["P_node_yr"] is not None else "—"
                pp = f"{r['P_peri_yr']:.0f}" if r["P_peri_yr"] is not None else ("lib" if (r["kozai_lib_frac"] or 0) >= 0.90 else "—")
                md.append(
                    f"| `{r['name']}` | {src_tag} | {sg}{fmt_hv(r['H_V'])} | {fmt_diam(r['diameter_km'])} | "
                    f"{r['a_mean_mkm']:.3f} | {r['P_mean_days']:.1f} | "
                    f"{r['e_mean']:.3f} ({r['e_min']:.3f}–{r['e_max']:.3f}) | "
                    f"{r['i_jorb_mean_deg']:.2f} ({r['i_jorb_min_deg']:.1f}–{r['i_jorb_max_deg']:.1f}) | "
                    f"{r['i_ecl_mean_deg']:.2f} | {r['q_min_mkm']:.2f}–{r['Q_max_mkm']:.2f} | "
                    f"{pn} | {pp} | {r['kozai_lib_frac']:.2f} |"
                )

    return "\n".join(md) + "\n"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_tables(root, stem, data):
    path = root / (stem + ".csv")
    with path.open(encoding="utf-8", newline="") as f:
        fields = next(csv.reader(f))
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.writer(f)
        out.writerow(fields)
        for m in data["moons"]:
            out.writerow(";".join(m[k]) if isinstance(m.get(k), list) else m.get(k) for k in fields)
    text = json.dumps(data, indent=2, allow_nan=False)
    path.with_suffix(".json").write_text(text + ("\n" if stem == CAT else ""), encoding="utf-8")


def update_atlas(root, changed, means):
    atlas = read_json(root / ATLAS)
    extras = {m["name"]: m for m in atlas["extra_moons"]}
    for m in changed:
        name = m["name"]
        report = m["external_updates"][-1]
        public = report["public_id"]
        entry = extras.setdefault(name, {})
        keys = ("name group a_mkm e i_deg om_deg w_deg M_deg P_days n_obs n_opp arc_days "
                "date_start date_end rms_2d_arcsec H_V aliases").split()
        entry.update({k: m[k] for k in keys})
        entry.setdefault("public_id", public)
        entry.setdefault("note", f"Public candidate {public} ({report['credit']}). See SOURCES.md.")
        keys = "a_mean_mkm e_mean i_ecl_mean_deg i_jorb_mean_deg P_mean_days diameter_km".split()
        if m.get("subgroup"):
            keys.append("subgroup")
        atlas["means"][name] = {k: means[name][k] for k in keys}
    if set(atlas["means"]) != set(means):
        raise ValueError("Viewer and mean-element rosters differ")
    atlas["extra_moons"] = list(extras.values())
    # Preserve the atlas's one-object-per-line format.
    lines = []
    for key, value in atlas.items():
        if isinstance(value, dict):
            body = ",\n".join(f"    {json.dumps(k)}: {json.dumps(v, allow_nan=False)}" for k, v in value.items())
            formatted = "{\n" + body + "\n  }"
        elif isinstance(value, list):
            body = ",\n".join("    " + json.dumps(v, allow_nan=False) for v in value)
            formatted = "[\n" + body + "\n  ]"
        else:
            formatted = json.dumps(value)
        lines.append(f"  {json.dumps(key)}: {formatted}")
    (root / ATLAS).write_text("{\n" + ",\n".join(lines) + "\n}\n", encoding="utf-8")


def update_sources(root, changed, blocks):
    path = root / "SOURCES.md"
    text = path.read_text(encoding="utf-8")
    head, table = text.split("## Summary Table (", 1)
    table, tail = table.split("\n---\n", 1)
    count = len(blocks)
    records = sum(map(len, blocks.values()))
    lines = records + count - 1
    table = re.sub(r"^\d+ Candidates\)", f"{count} Candidates)", table)
    for m in changed:
        name = m["name"]
        report = m["external_updates"][-1]
        pid = report["public_id"]
        link = f"[{report['credit']}]({report['url']})"
        old = next((s for s in table.splitlines() if s.startswith(f"| `{name}` |")), None)
        if old:
            cells = [x.strip() for x in old.strip("|").split("|")]
            if len(cells) != 10:
                raise ValueError(f"SOURCES.md: expected ten columns for {name}")
            public, sources = cells[1], cells[9]
            if pid in report["new_aliases"] and pid not in report["itf"]:
                public += f" / `{pid}`"
            if f"({report['url']})" not in sources:
                sources += " · " + link
        else:
            public, sources = f"`{pid}`", link
            if report["public_only"]:
                public += " (no ITF match)"
        group = m["group"] + (f" ({m['subgroup']})" if m.get("subgroup") else "")
        row = (f"| `{name}` | {public} | {group} | {m['n_opp']} | {m['n_obs']} | {m['arc_days']:.1f} | "
               f"{m['date_start'][:7]}–{m['date_end'][:7]} | {m['rms_2d_arcsec']:.3f}″ | {m['H_V']:.2f} | {sources} |")
        table = table.replace(old, row) if old else table.rstrip() + "\n" + row + "\n"
    if "(no ITF match)" in table and "provisional public ID" not in table:
        table = table.replace("excluding archival precoveries.", "excluding archival precoveries. "
                              "Objects without a verified ITF match use a provisional public ID.", 1)
    external = count - table.count("| This project")
    head = re.sub(r"\d+ additional multi-opposition Jovian", f"{external} additional multi-opposition Jovian", head)
    head = re.sub(r"`\d+` lines, `\d+` records, `\d+` blocks", f"`{lines}` lines, `{records}` records, `{count}` blocks", head)
    tail = re.sub(r"combined astrometry for all \d+ candidates.*?blocks\)\.",
                  f"combined astrometry for all {count} candidates under their local names "
                  f"(`{lines}` lines, `{records}` non-blank 80-column MPC records across {count} blocks).", tail)
    tail = tail.replace("bringing their fitted counts to", "bringing their December 2026 fitted counts to")
    tail = re.sub(r"All \d+ orbits were fit locally", f"All {count} orbits were fit locally", tail)
    path.write_text(head + "## Summary Table (" + table + "\n---\n" + tail, encoding="utf-8")
    return external


def update_totals(root, total, extras, external):
    viewer = total + sum(not m["multi_year"] for m in read_json(root / "data/orbits/jmrd_orbits.json"))
    # Match only the live summaries, never the counts in historical reports.
    for file, edits in {
        "README.md": [(r"\d+ multi-opposition Jovian moons and candidates", f"{total} multi-opposition Jovian moons and candidates"),
                      (r"have published \*\*\d+\*\* additional Jovian", f"have published **{external}** additional Jovian")],
        "viz/index.html": [(r"\d+ moons &middot; 115 known", f"{viewer} moons &middot; 115 known"),
                           (r"37 JMRD &middot; \d+ other public</p>", f"37 JMRD &middot; {extras} other public</p>")],
        "SUMMARY.md": [(r"\d+ entries\)", f"{viewer} entries)"),
                       (r"\d+ other candidates", f"{extras} other candidates"),
                       (r"\d+ other candidates \(\d+ total\)", f"{extras} other candidates ({viewer} total)"),
                       (r"mean elements for \d+ objects", f"mean elements for {total} objects"),
                       (r"\d+ external \+ 4 project", f"{external} external + 4 project")],
        "REPLICATION.md": [(r"\d+ other candidates", f"{extras} other candidates"),
                           (r"\d+ external \+ 4 project ITF/archival linkages; \d+ total",
                            f"{external} external + 4 project ITF/archival linkages; {total} total")],
    }.items():
        path = root / file
        text = path.read_text(encoding="utf-8")
        for pattern, new in edits:
            text, matches = re.subn(pattern, new, text)
            if not matches:
                raise ValueError(f"{file}: missing live count matching {pattern!r}; check the template")
        path.write_text(text, encoding="utf-8")


def render(root, catalog, blocks, extras, changed, computed):
    """Reindex every physical line (including spacecraft continuations), not just observations."""
    rows = catalog["moons"]
    counts = catalog["counts"]
    groups = list(counts["by_group"])
    rows.sort(key=lambda m: (groups.index(m["group"]), m["a_mkm"]))
    counts.update(total_confirmed=len(rows), by_source=Counter(m["source"] for m in rows),
                  by_group=Counter(m["group"] for m in rows),
                  by_subgroup=Counter(m["subgroup"] for m in rows if m.get("subgroup")))
    catalog["generated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S")
    records = []
    for m in rows:
        if m["n_obs"]:
            lines = blocks[m["mpc_id"]]
            if sum(line[14] != "s" for line in lines) != m["n_obs"]:
                raise ValueError(f"Inconsistent astrometry count for {m['name']}")
            m["mpc_first_line"] = len(records) + 1
            records.extend(lines)
    if len(records) != sum(map(len, blocks.values())):
        raise ValueError("Unassigned master observations")
    catalog["astrometry"].update(observations=sum(m["n_obs"] or 0 for m in rows),
                                  lines=len(records), objects=len(blocks))
    (root / MASTER).write_text("\n".join(records) + "\n", encoding="ascii")
    (root / EXTRA).write_text("\n\n".join("\n".join(v) for v in extras.values()) + "\n", encoding="ascii")
    write_tables(root, CAT, catalog)
    data = read_json(root / (MEAN + ".json"))
    means = {m["name"]: m for m in data["moons"]}
    means.update({m["name"]: m for m in computed})
    if (len(rows) != len(means) or {m["name"] for m in rows} != means.keys()
            or any(m["status"] != 0 for m in means.values())):
        raise ValueError("Inconsistent or unbound mean elements")
    # Mean tables have always listed the Galileans before the inner moons.
    ordered = sorted(rows, key=lambda m: m["group"] != "Galilean")
    data.update(n_moons=len(rows), moons=[means[m["name"]] for m in ordered])
    data["integrator"]["irregular"] = data["integrator"]["irregular"].replace(
        "substeps 0.5 d <12 Mkm", "substeps 1 d <12 Mkm, 0.5 d <7 Mkm")
    data["photometry_note"] = re.sub(r"from catalog or fits \(\d+\)", "from catalog or fits", data["photometry_note"])
    write_tables(root, MEAN, data)
    (root / "catalog/MEAN_ELEMENTS_1000YR.md").write_text(mean_markdown(data), encoding="utf-8")
    update_atlas(root, changed, means)
    external = update_sources(root, changed, extras)
    update_totals(root, len(rows), len(extras), external)
    for src, dst, override, unc in target_specs(root):
        if src in (root / MASTER, root / EXTRA):
            text, _, stats = convert_mpc80_file_to_ades_psv(src, jmrd_override=override, row_uncertainties=unc)
            expected = sum(map(len, extras.values())) if src == root / EXTRA else catalog["astrometry"]["observations"]
            if stats["output_rows"] != expected:
                raise ValueError(f"{src}: ADES record count mismatch")
            dst.write_text(text, encoding="utf-8")
    for builder in ("build_tracklet_crosswalk.py", "06_build_3d_viewer.py"):
        subprocess.run([sys.executable, str(Path(__file__).with_name(builder))], check=True,
                       env={**os.environ, "JOVIAN_HUNT_ROOT": str(root)})
