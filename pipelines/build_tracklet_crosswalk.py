#!/usr/bin/env python3
"""Build a reproducible three-planet moon <-> tracklet crosswalk.

Reads only tracked repository files (zero network or work/ dependencies):
  - catalog/multi_opp_moons_catalog.csv
  - data/orbits/jmrd_orbits.csv
  - data/orbits/jmrd_dispositions.csv
  - data/orbits/outer_extra_moons.json
  - SOURCES.md

Writes:
  - catalog/tracklet_crosswalk.csv   (long-format reverse lookup)
  - catalog/TRACKLET_CROSSWALK.md    (human-readable tables by planet)
"""
from __future__ import annotations

import csv
import json
import os
import re
from collections import Counter
from pathlib import Path

REPO = Path(os.environ.get("JOVIAN_HUNT_ROOT", Path(__file__).resolve().parent.parent))
CAT_DIR = REPO / "catalog"
JUP_CAT = CAT_DIR / "multi_opp_moons_catalog.csv"
JMRD_ORBITS = REPO / "data/orbits/jmrd_orbits.csv"
JMRD_DISP = REPO / "data/orbits/jmrd_dispositions.csv"
OUTER_JSON = REPO / "data/orbits/outer_extra_moons.json"
SOURCES_MD = REPO / "SOURCES.md"

OUT_CSV = CAT_DIR / "tracklet_crosswalk.csv"
OUT_MD = CAT_DIR / "TRACKLET_CROSSWALK.md"

PACKED_MPC_RE = re.compile(r"^(?:SK\d{2}[JSU]\d{2}[0-9A-Z]|J\d{3}S)$")
JMRD_ALIAS_RE = re.compile(r"^JMRD\d+$")
EMV_RE = re.compile(r"^EMv\d+$")
SUBARU_PUBLIC_RE = re.compile(r"^S0[23]B\d{3}$")
SHEPPARD_S85_RE = re.compile(r"^S85\d+[a-z]?$")
SAT_PUBLIC_RE = re.compile(r"^S-[0-9A-F]{6}$")

# Tracklets excluded from orbital fits / catalog aliases but mapped here for MPC disambiguation.
CROSSWALK_ONLY_ITF: dict[tuple[str, str], tuple[str, ...]] = {
    # Sheppard 2003-02-05/06 (568) JMRD repeats (T09 reductions used instead)
    ("Jupiter", "JMRD223"): ("S85174",),
    ("Jupiter", "JMRD226"): ("S85175",),
    ("Jupiter", "JMRD227"): ("S85175b",),
    ("Jupiter", "JMRD236"): ("S85202b",),
    ("Jupiter", "JMRD237"): ("S85207b",),
    ("Jupiter", "JMRD242"): ("S85279c",),
    ("Jupiter", "JMRD256"): ("S85287",),
    ("Jupiter", "JMRD258"): ("S85294",),
    # Extended published Jupiter moons
    ("Jupiter", "S/2017 J 13"): ("j1149c8",),
    ("Jupiter", "S/2017 J 17"): ("j1142c2",),
    ("Jupiter", "S/2017 J 9"): ("109a30",),
    ("Jupiter", "S/2003 J 4"): ("je15246",),
    ("Jupiter", "Dia"): ("C3wV1MT", "C3zc1Lc"),
    ("Jupiter", "Eirene"): ("A0sW1Ms", "C3zc1Oe"),
    ("Jupiter", "Eupheme"): ("C3za1L4",),
    ("Jupiter", "S/2011 J 1"): ("C3za1Iw",),
    # Unextended published Jupiter moons from local ITF file
    ("Jupiter", "S/2017 J 6"): ("C3zc1Kh",),
    ("Jupiter", "S/2018 J 5"): ("jw14908",),
    ("Jupiter", "S/2010 J 1"): ("C3za1M0",),
    ("Jupiter", "Philophrosyne"): ("C3za1M2",),
    ("Jupiter", "Ersa"): ("C3za1Oa",),
    ("Jupiter", "S/2003 J 16"): ("C3zc1KN",),
}

ARCHIVAL_NOTES = {
    "j5w8417": "2017 DECam archival",
    "j5w8418": "2018 DECam archival",
    "j8t0917": "2017 Subaru HSC archival (A. Sibilev)",
    "j17j7ar": "archival recovery; not yet in MPC ADES submission package",
    "j21j3ar": "archival recovery; not yet in MPC ADES submission package",
    "j21j5ar": "archival recovery; not yet in MPC ADES submission package",
}

SPECIAL_ITF_NOTES = {
    ("Jupiter", "jcc8sep", "jcc8sep"): "2021-09-05 only",
    ("Jupiter", "K1047c8", "K1047c8"): "2022-10-15 only",
    ("Jupiter", "118a12", "118a12"): "2003 only",
    ("Jupiter", "S1011322", "j3c036c"): "singleton with j4c036c",
    ("Jupiter", "JMRD251", "S85180"): "T09 reductions used instead",
    ("Jupiter", "JMRD243", "S85279b"): "T09 reductions used instead",
    ("Jupiter", "S/2017 J 17", "jw14930"): "",
    ("Jupiter", "S/2018 J 5", "jw14908"): "2018-05-12, 2018-05-19 only",
    ("Jupiter", "S/2021 J 8", "J1wc5"): "",
    ("Saturn", "S/2019 S 32", "T09655"): "2007-01-17 only",
    ("Saturn", "S/2023 S 23", "S64574"): "tentative; pending 4th season",
}

ITF_LIKE_IN_SOURCES = {
    "j1161c4", "j03r94a19", "j22r94a24", "j3c115a", "j2055c2",
    "K705616", "j1c125a", "j2140c6", "JMRDS12", "j1c142b", "j3131c5",
}

PLANET_ORDER = {"Jupiter": 0, "Saturn": 1, "Uranus": 2}
CAT_ORDER = {
    "jmrd": 0,
    "jmrd_single_opp": 1,
    "project_linkage": 2,
    "external_public": 3,
    "published_extended": 4,
    "published": 5,
}
ID_TYPE_ORDER = {"itf_tracklet": 0, "jmrd_alias": 1, "public_id": 2, "archival_tag": 3}

CSV_COLS = [
    "planet", "tracklet_id", "id_type", "moon_name", "category",
    "group", "subgroup", "mpc_id", "n_opp", "n_obs", "note",
]


def parse_sources_jupiter() -> tuple[dict[str, list[str]], set[str]]:
    """Parse the Jupiter summary table in SOURCES.md.

    Returns (public_ids_by_local_name, project_linkage_names).
    """
    text = SOURCES_MD.read_text(encoding="utf-8")
    m = re.search(r"## Summary Table \((\d+) Candidates\)(.*?)\n---\n", text, re.S)
    if not m:
        raise ValueError("Could not locate Jupiter Summary Table in SOURCES.md")
    pub_ids: dict[str, list[str]] = {}
    project_names: set[str] = set()
    count = int(m.group(1))
    for ln in m.group(2).splitlines():
        if not ln.startswith("| `"):
            continue
        cols = [c.strip() for c in ln.strip().strip("|").split("|")]
        if len(cols) < 10:
            continue
        local_name = cols[0].strip("` ")
        pub_col = cols[1]
        src_col = cols[9]
        if src_col.startswith("This project"):
            project_names.add(local_name)
        tokens = re.findall(r"`([^`]+)`", pub_col)
        cleaned = []
        for tok in tokens:
            t = tok.strip()
            if not t or (t == local_name and "(no ITF match)" not in pub_col):
                continue
            if t in ITF_LIKE_IN_SOURCES:
                continue
            cleaned.append(t)
        pub_ids[local_name] = cleaned
    if len(pub_ids) != count:
        raise ValueError(f"Expected {count} rows in SOURCES.md Jupiter table, got {len(pub_ids)}")
    if project_names != {"S229424", "j4c0371", "j1c0071", "jw14948"}:
        raise ValueError(f"Unexpected project_names from SOURCES.md: {sorted(project_names)}")
    return pub_ids, project_names


def classify_jupiter_token(tok: str) -> str:
    if tok in ARCHIVAL_NOTES:
        return "archival_tag"
    if EMV_RE.match(tok):
        return "public_id"
    if JMRD_ALIAS_RE.match(tok):
        return "jmrd_alias"
    return "itf_tracklet"


def add_token(
    store: dict[str, tuple[str, str]],
    raw_tok: str,
    planet: str,
    moon_name: str,
    forced_type: str | None = None,
) -> None:
    tok = raw_tok.strip()
    if not tok or PACKED_MPC_RE.match(tok) or SUBARU_PUBLIC_RE.match(tok):
        return
    note = ""
    if "@" in tok:
        base, qualifier = tok.split("@", 1)
        tok = base.strip()
        if qualifier.strip():
            note = f"{qualifier.strip()} only"
    if not tok or PACKED_MPC_RE.match(tok) or SUBARU_PUBLIC_RE.match(tok):
        return
    id_type = forced_type or classify_jupiter_token(tok)
    special_key = (planet, moon_name, tok)
    if special_key in SPECIAL_ITF_NOTES:
        note = SPECIAL_ITF_NOTES[special_key]
    elif planet == "Jupiter" and moon_name.startswith("JMRD") and SHEPPARD_S85_RE.match(tok):
        note = "T09 reductions used instead"
    elif not note:
        note = ARCHIVAL_NOTES.get(tok, "")
    if tok in store:
        prev_type, prev_note = store[tok]
        if special_key in SPECIAL_ITF_NOTES:
            merged_note = SPECIAL_ITF_NOTES[special_key]
        else:
            # Prefer richer qualifier note when deduplicating aliases
            merged_note = note if len(note) >= len(prev_note) else prev_note
        store[tok] = (prev_type, merged_note)
    else:
        store[tok] = (id_type, note)


def build_crosswalk_data() -> tuple[list[dict], list[dict]]:
    """Return (moon_summaries, csv_rows)."""
    pub_ids_map, project_names = parse_sources_jupiter()

    # Cross-check JMRD dispositions
    with JMRD_DISP.open(encoding="utf-8") as f:
        disp_rows = list(csv.DictReader(f))
    disp_alias = {r["designation"]: r["alias_of"] for r in disp_rows if r["status"] in ("alias", "known")}
    expected_disp = {
        "JMRD205": "JMRD227",
        "JMRD206": "JMRD251",
        "JMRD211": "JMRD261",
        "JMRD213": "S/2011 J 4",
        "JMRD216": "JMRD304",
        "JMRD221": "S/2021 J 7",
        "JMRD224": "S/2021 J 7",
        "JMRD265": "S/2021 J 8",
    }
    if disp_alias != expected_disp:
        raise ValueError(f"jmrd_dispositions mismatch: {disp_alias} != {expected_disp}")

    moons: list[dict] = []

    # 1. Jupiter multi-opp moons with aliases/extensions
    with JUP_CAT.open(encoding="utf-8") as f:
        j_rows = list(csv.DictReader(f))
    for r in j_rows:
        src = r["source"]
        has_links = bool(
            r["aliases"].strip()
            or r["ext_sources"].strip()
            or ("Jupiter", r["name"]) in CROSSWALK_ONLY_ITF
        )
        if src == "published" and not has_links:
            continue
        name = r["name"]
        if src == "jmrd":
            category = "jmrd"
        elif src.startswith("extra_unpublished"):
            category = "project_linkage" if name in project_names else "external_public"
        elif src == "published_extended":
            category = "published_extended"
        else:
            category = "published"

        tokens: dict[str, tuple[str, str]] = {}
        # JMRDS names are survey tracklets, unlike numbered JMRD designations.
        if category in ("project_linkage", "external_public") or name.startswith("JMRDS"):
            public = pub_ids_map.get(name, [])
            add_token(tokens, name, "Jupiter", name, forced_type="public_id" if name in public else None)
            for pid in public:
                add_token(tokens, pid, "Jupiter", name, forced_type="public_id")
        for raw in r["aliases"].split(";"):
            add_token(tokens, raw, "Jupiter", name)
        # Ensure ext_sources tags (e.g. JMRD213(+6), j5w8417(+2)) are represented too
        for raw in r["ext_sources"].split(";"):
            tag = raw.strip().partition("(+")[0]
            add_token(tokens, tag, "Jupiter", name)
        for tok in CROSSWALK_ONLY_ITF.get(("Jupiter", name), ()):
            add_token(tokens, tok, "Jupiter", name, forced_type="itf_tracklet")

        span = f"{r['date_start'][:7]}–{r['date_end'][:7]}" if r["date_start"] and r["date_end"] else ""
        moons.append({
            "planet": "Jupiter",
            "moon_name": name,
            "category": category,
            "group": r["group"],
            "subgroup": r["subgroup"],
            "mpc_id": r["mpc_id"],
            "n_opp": r["n_opp"],
            "n_obs": r["n_obs"],
            "span": span,
            "tokens": tokens,
        })

    # 2. Jupiter single-opposition JMRDs (no external ITF tracklets yet)
    with JMRD_ORBITS.open(encoding="utf-8") as f:
        jorb_rows = list(csv.DictReader(f))
    for r in jorb_rows:
        if r["n_opp"] != "1":
            continue
        span = f"{r['date_start'][:7]}–{r['date_end'][:7]}" if r["date_start"] and r["date_end"] else ""
        tokens: dict[str, tuple[str, str]] = {}
        for tok in CROSSWALK_ONLY_ITF.get(("Jupiter", r["name"]), ()):
            add_token(tokens, tok, "Jupiter", r["name"], forced_type="itf_tracklet")
        moons.append({
            "planet": "Jupiter",
            "moon_name": r["name"],
            "category": "jmrd_single_opp",
            "group": r["group"],
            "subgroup": "",
            "mpc_id": r["name"],
            "n_opp": r["n_opp"],
            "n_obs": r["n_obs"],
            "span": span,
            "tokens": tokens,
        })

    # 3. Saturn & Uranus external public candidates + extended published refits
    outer = json.loads(OUTER_JSON.read_text(encoding="utf-8"))
    for pk in ("saturn", "uranus"):
        planet = pk.title()
        for c in outer[pk]:
            name = c["name"]
            tokens = {}
            add_token(tokens, name, planet, name, forced_type="itf_tracklet")
            for al in c.get("aliases") or []:
                ftype = "public_id" if (
                    (planet == "Saturn" and SAT_PUBLIC_RE.match(al))
                    or (planet == "Uranus" and al == "D101")
                ) else "itf_tracklet"
                add_token(tokens, al, planet, name, forced_type=ftype)
            span = f"{c['date_start'][:7]}–{c['date_end'][:7]}"
            moons.append({
                "planet": planet,
                "moon_name": name,
                "category": "external_public",
                "group": c["group"],
                "subgroup": c.get("subgroup", ""),
                "mpc_id": "",
                "n_opp": str(c["n_opp"]),
                "n_obs": str(c["n_obs"]),
                "span": span,
                "tokens": tokens,
            })
        for rf in outer.get(f"{pk}_refits", []):
            name = rf["name"]
            tokens = {}
            for trk in rf.get("itf_tracklets") or []:
                add_token(tokens, trk, planet, name, forced_type="itf_tracklet")
            span = f"{rf['date_start'][:7]}–{rf['date_end'][:7]}"
            moons.append({
                "planet": planet,
                "moon_name": name,
                "category": "published_extended",
                "group": rf["group"],
                "subgroup": rf.get("subgroup", ""),
                "mpc_id": rf.get("packed", ""),
                "n_opp": str(rf["n_opp"]),
                "n_obs": str(rf["n_obs"]),
                "span": span,
                "tokens": tokens,
            })

    # Verify JMRD disposition mappings are present
    lookup = {}
    csv_rows: list[dict] = []
    for m in moons:
        for tid, (id_type, note) in m["tokens"].items():
            key = (m["planet"], tid)
            if key in lookup and lookup[key] != m["moon_name"]:
                raise ValueError(f"Collision on {key}: {lookup[key]} vs {m['moon_name']}")
            lookup[key] = m["moon_name"]
            csv_rows.append({
                "planet": m["planet"],
                "tracklet_id": tid,
                "id_type": id_type,
                "moon_name": m["moon_name"],
                "category": m["category"],
                "group": m["group"],
                "subgroup": m["subgroup"],
                "mpc_id": m["mpc_id"],
                "n_opp": m["n_opp"],
                "n_obs": m["n_obs"],
                "note": note,
            })

    # Cross-planet global uniqueness check on tracklet_id too
    global_seen: dict[str, tuple[str, str]] = {}
    for row in csv_rows:
        tid = row["tracklet_id"]
        owner = (row["planet"], row["moon_name"])
        if tid in global_seen and global_seen[tid] != owner:
            raise ValueError(f"Global tracklet_id collision on {tid}: {global_seen[tid]} vs {owner}")
        global_seen[tid] = owner

    for jmrd_id, target in expected_disp.items():
        if lookup.get(("Jupiter", jmrd_id)) != target:
            raise ValueError(f"Expected {jmrd_id} -> {target}, got {lookup.get(('Jupiter', jmrd_id))}")

    moons.sort(key=lambda m: (PLANET_ORDER[m["planet"]], CAT_ORDER[m["category"]], m["moon_name"]))
    csv_rows.sort(
        key=lambda r: (
            PLANET_ORDER[r["planet"]],
            CAT_ORDER[r["category"]],
            r["moon_name"],
            ID_TYPE_ORDER[r["id_type"]],
            r["tracklet_id"],
        )
    )
    return moons, csv_rows


def fmt_tokens(m: dict, id_type: str, exclude_self: bool = False) -> str:
    items = []
    for tid, (t, note) in sorted(m["tokens"].items()):
        if t != id_type:
            continue
        if exclude_self and tid == m["moon_name"]:
            continue
        items.append(f"`{tid}` ({note})" if note else f"`{tid}`")
    return ", ".join(items) if items else "—"


def fmt_group(m: dict) -> str:
    return f"{m['group']} ({m['subgroup']})" if m["subgroup"] else m["group"]


def render_markdown(moons: list[dict], csv_rows: list[dict]) -> str:
    by_p = Counter(m["planet"] for m in moons)
    by_type = Counter(r["id_type"] for r in csv_rows)

    def subset(planet: str, cats: tuple[str, ...]) -> list[dict]:
        return [m for m in moons if m["planet"] == planet and m["category"] in cats]

    j_jmrd = subset("Jupiter", ("jmrd", "jmrd_single_opp"))
    j_single = sum(m["category"] == "jmrd_single_opp" for m in j_jmrd)
    j_proj = subset("Jupiter", ("project_linkage",))
    j_ext = subset("Jupiter", ("external_public",))
    j_pub = subset("Jupiter", ("published_extended", "published"))
    j_pub_ext = sum(m["category"] == "published_extended" for m in j_pub)
    j_pub_alias = len(j_pub) - j_pub_ext
    s_ext = subset("Saturn", ("external_public",))
    s_pub = subset("Saturn", ("published_extended",))
    u_ext = subset("Uranus", ("external_public",))
    u_pub = subset("Uranus", ("published_extended",))

    lines = [
        f"# Moon ↔ Tracklet Crosswalk (`{len(moons)}` Moons · `{len(csv_rows)}` Linked IDs)",
        "",
        "Consolidated lookup mapping moons with linked ITF/survey tracklets, JMRD aliases, public designations, and local archival recovery tags across **Jupiter**, **Saturn**, and **Uranus**.",
        "",
        f"- **Moons covered:** `{len(moons)}` total — **Jupiter** `{by_p['Jupiter']}` "
        f"(`{len(j_jmrd)}` JMRD, `{len(j_proj)}` project non-JMRD linkages, "
        f"`{len(j_ext)}` external public, `{len(j_pub)}` published) · "
        f"**Saturn** `{by_p['Saturn']}` (`{len(s_ext)}` external public, `{len(s_pub)}` extended published) · "
        f"**Uranus** `{by_p['Uranus']}` (`{len(u_ext)}` external public, `{len(u_pub)}` extended published).",
        f"- **Unique linked IDs in [`tracklet_crosswalk.csv`](tracklet_crosswalk.csv):** `{len(csv_rows)}` (`{by_type['itf_tracklet']}` ITF/survey tracklets, `{by_type['public_id']}` public designations, `{by_type['jmrd_alias']}` JMRD aliases, `{by_type['archival_tag']}` local archival recovery tags). Packed MPC designations (`SK*`, `J*S`) are kept in `mpc_id` rather than repeated as tracklets, and local Subaru blind-search IDs (`S02B*`, `S03B*`) are omitted.",
        "- **Generated by:** [`pipelines/build_tracklet_crosswalk.py`](../pipelines/build_tracklet_crosswalk.py) (verified by [`tests/test_tracklet_crosswalk.py`](../tests/test_tracklet_crosswalk.py)).",
        "- **Single-opp JMRDs:** `JMRD235`, `JMRD237`, and `JMRD239` remain single-opposition (`JMRD237` has only a same-night Sheppard `568` ITF repeat, `S85207b`).",
        "",
        "---",
        "",
        f"## Jupiter (`{by_p['Jupiter']}` Moons)",
        "",
        f"### JMRD Candidates (`{len(j_jmrd)}`: `{len(j_jmrd) - j_single}` multi-opp + `{j_single}` single-opp)",
        "",
        "| Moon | Group | Opp | Obs | Date Span | Linked ITF/Survey Tracklets | JMRD Aliases | Public ID(s) |",
        "|---|---|---:|---:|---|---|---|---|",
    ]
    for m in j_jmrd:
        lines.append(
            f"| `{m['moon_name']}` | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | {m['span']} | "
            f"{fmt_tokens(m, 'itf_tracklet')} | {fmt_tokens(m, 'jmrd_alias')} | {fmt_tokens(m, 'public_id')} |"
        )

    lines += [
        "",
        f"### Project Non-JMRD Linkages (`{len(j_proj)}`, pending review)",
        "",
        "| Local ID | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---:|---:|---|---|",
    ]
    for m in j_proj:
        linked = fmt_tokens(m, "itf_tracklet")
        public = fmt_tokens(m, "public_id")
        if public != "—":
            linked += f" · Public IDs: {public}"
        lines.append(
            f"| `{m['moon_name']}` | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | {m['span']} | "
            f"{linked} |"
        )

    lines += [
        "",
        f"### External Public Candidates (`{len(j_ext)}`)",
        "",
        "Local names use the earliest linked ITF observation, not an archival precovery. "
        "`EMv` aliases are [Skydex](../SOURCES.md) public IDs.",
        "",
        "| Primary ID | Other Public ID(s) | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---|---:|---:|---|---|",
    ]
    if any(m["tokens"][m["moon_name"]][0] == "public_id" for m in j_ext):
        lines.insert(-3, "Candidates with no verified ITF match use their public ID provisionally.")
    for m in j_ext:
        lines.append(
            f"| `{m['moon_name']}` | {fmt_tokens(m, 'public_id', exclude_self=True)} | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{m['span']} | {fmt_tokens(m, 'itf_tracklet')} |"
        )

    lines += [
        "",
        f"### Published Moons with Linked Tracklets / Extensions (`{len(j_pub)}`: `{j_pub_ext}` extended + `{j_pub_alias}` with ITF aliases)",
        "",
        "| Moon | MPC ID | Status | Group | Opp | Obs | Linked ITF Tracklets | JMRD Aliases | Archival Tags |",
        "|---|---|---|---|---:|---:|---|---|---|",
    ]
    for m in j_pub:
        status = "extended" if m["category"] == "published_extended" else "alias only"
        lines.append(
            f"| `{m['moon_name']}` | `{m['mpc_id']}` | {status} | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{fmt_tokens(m, 'itf_tracklet')} | {fmt_tokens(m, 'jmrd_alias')} | {fmt_tokens(m, 'archival_tag')} |"
        )

    lines += [
        "",
        "---",
        "",
        f"## Saturn (`{by_p['Saturn']}` Moons)",
        "",
        f"### External Public Candidates (`{len(s_ext)}`)",
        "",
        "| Local ID | Public ID(s) | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---|---:|---:|---|---|",
    ]
    for m in s_ext:
        lines.append(
            f"| `{m['moon_name']}` | {fmt_tokens(m, 'public_id')} | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{m['span']} | {fmt_tokens(m, 'itf_tracklet')} |"
        )

    lines += [
        "",
        f"### Extended Published Moons (`{len(s_pub)}`)",
        "",
        "| Moon | MPC ID | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---|---:|---:|---|---|",
    ]
    for m in s_pub:
        lines.append(
            f"| `{m['moon_name']}` | `{m['mpc_id']}` | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{m['span']} | {fmt_tokens(m, 'itf_tracklet')} |"
        )

    lines += [
        "",
        "---",
        "",
        f"## Uranus (`{by_p['Uranus']}` Moons)",
        "",
        f"### External Public Candidates (`{len(u_ext)}`)",
        "",
        "| Local ID | Public ID(s) | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---|---:|---:|---|---|",
    ]
    for m in u_ext:
        lines.append(
            f"| `{m['moon_name']}` | {fmt_tokens(m, 'public_id')} | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{m['span']} | {fmt_tokens(m, 'itf_tracklet')} |"
        )

    lines += [
        "",
        f"### Extended Published Moons (`{len(u_pub)}`)",
        "",
        "| Moon | MPC ID | Group | Opp | Obs | Date Span | Linked ITF Tracklets |",
        "|---|---|---|---:|---:|---|---|",
    ]
    for m in u_pub:
        lines.append(
            f"| `{m['moon_name']}` | `{m['mpc_id']}` | {fmt_group(m)} | {m['n_opp']} | {m['n_obs']} | "
            f"{m['span']} | {fmt_tokens(m, 'itf_tracklet')} |"
        )

    return "\n".join(lines) + "\n"


def main() -> None:
    moons, csv_rows = build_crosswalk_data()
    CAT_DIR.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        w.writerows(csv_rows)
    md = render_markdown(moons, csv_rows)
    OUT_MD.write_text(md, encoding="utf-8")
    by_p = Counter(m["planet"] for m in moons)
    by_t = Counter(r["id_type"] for r in csv_rows)
    print(f"Wrote {OUT_CSV.relative_to(REPO)} ({len(csv_rows)} rows: {dict(by_t)})")
    print(f"Wrote {OUT_MD.relative_to(REPO)} ({len(moons)} moons: {dict(by_p)})")


if __name__ == "__main__":
    main()
