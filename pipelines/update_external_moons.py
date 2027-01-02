#!/usr/bin/env python3
"""Build a Jovian catalog update from ADES tables and optional local ITF tracklets. Preview by default."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from urllib.parse import urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jovian_moons.ades import cal_to_mjd, iso_to_mjd, mpc80_ra_dec_to_deg
from jovian_moons.ades_input import mpc_line, read_candidates, read_itf
from jovian_moons.config import REPO_ROOT
from jovian_moons.external_fit import fit_candidate
from jovian_moons.long_term import compute_means, el_to_icrf
from pipelines.external_products import (
    ANANKE_SUBGROUPS, CAT, EXTRA, MASTER, MEAN, UNC, ATLAS, VIEW, read_json, render,
)

# Only these files can be installed. The other inputs are read-only even on --apply.
PRODUCTS = (
    CAT + ".json", CAT + ".csv", MEAN + ".json", MEAN + ".csv", "catalog/MEAN_ELEMENTS_1000YR.md",
    EXTRA, EXTRA[:-4] + ".psv", MASTER, MASTER[:-4] + ".psv", UNC, ATLAS, VIEW,
    "catalog/tracklet_crosswalk.csv", "catalog/TRACKLET_CROSSWALK.md",
    "SOURCES.md", "README.md", "SUMMARY.md", "REPLICATION.md", "viz/index.html",
)
REPLACEMENTS = "data/astrometry/itf_replacements.csv"
INPUTS = (REPLACEMENTS, "data/orbits/jmrd_dispositions.csv", "data/orbits/jmrd_orbits.csv", "data/orbits/jmrd_orbits.json",
          "data/orbits/outer_extra_moons.json", "data/orbits/known_moons_elements.json",
          "viz/template_3d.html", "viz/orbital_atlas.js")


def unique_keys(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Duplicate metadata key: {key}")
        obj[key] = value
    return obj


def selected_tracklets(specs, path):
    """Only itf_rows requests observations; legacy itf mappings are identities."""
    requested = set()
    for public, spec in specs.items():
        if not isinstance(spec, dict):
            raise ValueError(f"{public}: expected a candidate metadata object")
        tags = spec.get("itf_rows", [])
        if not isinstance(tags, list):
            raise ValueError(f"{public}: itf_rows must list ITF IDs")
        for tag in tags:
            if not isinstance(tag, str) or not re.fullmatch(r"[A-Za-z0-9]{1,8}", tag) or tag in requested:
                raise ValueError(f"{public}: invalid or repeated itf_rows ID {tag!r}")
            requested.add(tag)
    if requested:
        if not path:
            raise ValueError("itf_rows requires --itf-file PATH")
        return read_itf(path, requested)
    if path:
        raise ValueError("--itf-file requires itf_rows in --metadata")
    return {}, None


def batches(args):
    """Resolve nightly labels explicitly. An archival timestamp is not an ITF date."""
    if (not args.credit.strip() or re.search(r"[\x00-\x1f|`\[\]<>]", args.credit)
            or args.credit.startswith("This project")):
        raise ValueError("Use a plain-text author or source label for --credit")
    if (not args.url.startswith("https://") or not urlsplit(args.url).hostname
            or re.search(r"[\s<>|`()\\\"]", args.url)):
        raise ValueError("Use an HTTPS source URL (percent-encode spaces and parentheses)")
    groups = defaultdict(list)
    for path in args.tables:
        for tag, rows in read_candidates(path).items():
            groups[tag].extend(rows)
    if args.metadata:
        specs = json.loads(args.metadata.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
        if not isinstance(specs, dict):
            raise ValueError("Metadata must be an object keyed by public ID")
    elif args.public_names:
        specs = {tag: {"itf": {}} for tag in groups}
    else:
        # The reviewed primary need not be the label of the oldest image.
        # A table alone cannot supply an ITF date for archival precoveries.
        specs = {tag: {} for tag in groups}
    local, itf_hash = selected_tracklets(specs, args.itf_file)
    if not groups and not local:
        raise ValueError("Supply ADES tables or select itf_rows in --metadata")
    used, primaries = set(), set()
    result = []
    allowed = {"itf", "itf_rows", "rows", "target", "seed", "H_V", "group", "subgroup"}
    for public, spec in specs.items():
        if (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", public)
                or spec.keys() - allowed):
            raise ValueError(f"Invalid candidate key or metadata fields for {public!r}")
        tags = spec.get("rows", [public])
        refs = spec.get("itf_rows", [])
        if not isinstance(tags, list) or not (tags or refs):
            raise ValueError(f"{public}: rows must list the input trkSub values")
        positions = []
        for tag in tags:
            if not isinstance(tag, str) or tag not in groups or tag in used:
                raise ValueError(f"{public}: missing or repeated trkSub {tag!r}")
            used.add(tag)
            positions.extend(groups[tag])
        itf = spec.get("itf", {})
        target = spec.get("target")
        if not isinstance(itf, dict) or (args.metadata and not target and not refs and "itf" not in spec):
            raise ValueError(f"{public}: supply confirmed ITF IDs and first UTC times, or an existing target")
        times = {}
        for tag in ([public] if args.itf_names else [*itf, *refs]):
            if (not re.fullmatch(r"[A-Za-z0-9]{1,8}", tag)
                    or re.fullmatch(r"(?:EMv|JMRD)\d+|J\d{3}S|SK\d{2}[JSU]\d{2}[A-Z0-9]|S0[23]B\d{3}", tag)):
                raise ValueError(f"{public}: invalid ITF ID {tag!r}")
        for tag, stamp in itf.items():
            if not isinstance(stamp, str) or not stamp.endswith("Z"):
                raise ValueError(f"{public}: invalid ITF ID or UTC time for {tag!r}")
            datetime.fromisoformat(stamp[:-1])
            times[tag] = iso_to_mjd(stamp)
        if refs:
            spec["itf"] = itf
            spec["itf_sha256"] = itf_hash
        for tag in refs:
            observations = local[tag]
            positions.extend(observations)
            first = min(observations, key=lambda r: iso_to_mjd(r["obsTime"]))["obsTime"]
            # Existing identity mappings may be rounded to whole seconds.
            if tag in times and abs(times[tag] - iso_to_mjd(first)) * 86400 > 1:
                raise ValueError(f"{public}: {tag} first ITF time disagrees with --itf-file")
            itf[tag] = first
            times[tag] = iso_to_mjd(first)
            print(f"{public}: {tag} · {len(observations)} ITF rows from {first}")
        if target is not None and (not isinstance(target, str) or not target):
            raise ValueError(f"{public}: invalid target")
        name = target or (min(times, key=times.get) if times else public)
        if times and (name not in times or times[name] != min(times.values())):
            raise ValueError(f"{public}: include the existing target as earliest ITF ID or review the rename separately")
        if times and list(times.values()).count(times[name]) > 1:
            raise ValueError(f"{public}: ambiguous earliest ITF observation")
        if name in primaries:
            raise ValueError(f"{name}: group related rows in one metadata entry")
        primaries.add(name)
        for key in ("seed", "H_V"):
            if key in spec:
                values = spec[key] if key == "seed" else [spec[key]]
                if (not isinstance(values, list) or len(values) != (6 if key == "seed" else 1)
                        or not all(type(x) in (int, float) and math.isfinite(x) for x in values)):
                    raise ValueError(f"{public}: invalid {key}")
        # Existing exposures win, then requested ITF reductions, then ADES.
        # The complete arc is sorted chronologically before the fit.
        positions.sort(key=lambda r: ("_mpc80" not in r, iso_to_mjd(r["obsTime"])))
        result.append((name, public, spec, positions))
    if used != groups.keys():
        raise ValueError(f"Unassigned trkSub values: {sorted(groups.keys() - used)}")
    return result


def blocks(path):
    result = defaultdict(list)
    for i, line in enumerate(path.read_text(encoding="ascii").splitlines(), 1):
        if not line:
            continue
        if len(line) != 80:
            raise ValueError(f"{path}:{i}: expected MPC80")
        result[line[:12].strip()].append(line)
    return dict(result)


def mjd(line):
    return cal_to_mjd(int(line[15:19]), int(line[20:22]), float(line[23:32]))


def sky(line):
    return map(float, mpc80_ra_dec_to_deg(line[32:34], line[35:37], line[38:44], line[44],
                                          line[45:47], line[48:50], line[51:56]))


class Exposures:
    """Index whole-second buckets. Multiple moons often share an exposure."""
    def __init__(self, master):
        self.index = defaultdict(list)
        for lines in master.values():
            for line in lines:
                if line[14] != "s":
                    self.add(line, check=False)

    def add(self, line, check=True):
        stn = line[77:80]
        telescope = {"807": "W84", "T09": "568", "T14": "568"}.get(stn, stn)
        sec = mjd(line) * 86400
        if check:
            ra, dec = sky(line)
            for bucket in range(int(sec) - 2, int(sec) + 3):
                for t, other in self.index.get((telescope, bucket), ()):
                    if abs(sec - t) > 2.00001:
                        continue
                    old_ra, old_dec = sky(other)
                    dx = math.remainder(ra - old_ra, 360) * math.cos(math.radians(dec))
                    close = math.hypot(dx, dec - old_dec) * 3600 <= 3
                    if line[:12].strip() == other[:12].strip():
                        if close:
                            return False
                        raise ValueError(f"Conflicting positions for {line[:12].strip()} at {line[15:32]}")
                    if close:
                        raise ValueError(f"{line[:12].strip()}: exposure overlaps {other[:12].strip()} at {line[15:32]}")
        self.index[telescope, int(sec)].append((sec, line))
        return True


def check_orbit(candidate, roster):
    # Conservative common-epoch proximity screen, not a proof of distinctness.
    pos, vel = el_to_icrf(candidate)
    for old in roster:
        if old["name"] == candidate["name"] or old["group"] in ("Inner", "Galilean"):
            continue
        r, v = el_to_icrf(old)
        if math.dist(pos, r) < 0.002 and math.dist(vel, v) < 0.00003:
            raise ValueError(f"{candidate['name']}: possible duplicate orbit of {old['name']}; review linkage")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(root, args):
    plans = batches(args)
    catalog = read_json(root / (CAT + ".json"))
    by_name = {m["name"]: m for m in catalog["moons"]}
    master, extras = blocks(root / MASTER), blocks(root / EXTRA)
    if set(extras) != {m["name"] for m in by_name.values() if m["source"].startswith("extra_unpublished")}:
        raise ValueError("External candidate astrometry does not match the catalog")
    owners = {key: m["name"] for m in by_name.values() for key in (m["name"], m["mpc_id"])}
    with (root / "catalog/tracklet_crosswalk.csv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            owners[r["tracklet_id"]] = r["moon_name"] if r["planet"] == "Jupiter" else r["planet"]
    missing = {m["name"] for m in read_json(root / "data/orbits/jmrd_orbits.json") if not m["multi_year"]}
    jmrd = blocks(root / "data/astrometry/jmrd_all_combined.mpc")
    exposures = Exposures({**master, **{name: jmrd[name] for name in missing}})
    # The reference time of a retired stack need not be an ITF exposure time.
    # Do not reintroduce those reductions when replaying the original reports.
    with (root / REPLACEMENTS).open(encoding="ascii", newline="") as f:
        retired = {(r["name"], r["stn"], r["superseded_mpc_key"]) for r in csv.DictReader(f)}
    changed, uncertainties = [], []
    hashes = [digest(p) for p in args.tables]
    vector_hash = digest(args.vectors) if args.vectors else None
    for name, public, spec, rows in plans:
        previous = by_name.get(name)
        if spec.get("target") and previous is None:
            raise ValueError(f"{name}: target is not a catalog primary name")
        if previous and name not in extras:
            raise ValueError(f"{name}: published or JMRD moon; use its dedicated recovery workflow")
        itf = spec.get("itf", {})
        if previous and itf and any(r.get("public_only") for r in previous.get("external_updates", [])):
            raise ValueError(f"{name}: first ITF linkage to a public-only primary requires a reviewed rename")
        aliases = list(dict.fromkeys([public, *itf]))
        for token in aliases:
            if re.fullmatch(r"JMRD\d+|J\d{3}S|SK\d{2}[JSU]\d{2}[A-Z0-9]", token):
                raise ValueError(f"{token}: reserved designation")
            if owners.setdefault(token, name) != name:
                raise ValueError(f"{token} already belongs to {owners[token]}")
        for tag in {row["trkSub"] for row in rows}:
            if tag in owners and owners[tag] != name:
                raise ValueError(f"Input trkSub {tag} already belongs to {owners[tag]}")
        additions = []
        for row in rows:
            line = mpc_line(row, name)
            if (name, line[77:80], line[15:56]) in retired or not exposures.add(line):
                continue
            additions.append(line)
            if row.get("rmsRA"):
                uncertainties.append([Path(EXTRA).name, name, line[77:80], line[15:56], row["rmsRA"],
                                      row["rmsDec"], row.get("rmsCorr", ""), f"external_{public}"])
        print(f"{public} -> {name}: {len(additions)} added, "
              f"{len(rows) - len(additions)} shared exposures skipped", flush=True)
        if not additions:
            continue
        if previous and not spec.get("target"):
            raise ValueError(f"{name}: to extend an existing candidate, specify target explicitly")
        # Some legacy fits contain ITF rows not present in the public-source copy.
        master[name] = sorted(master.get(name, []) + additions, key=mjd)
        extras[name] = sorted(extras.get(name, []) + additions, key=mjd)
        fit = fit_candidate(name, master[name], previous=previous, seed=spec.get("seed"),
                            h_v=spec.get("H_V"), vectors=args.vectors)
        if previous:
            moon = previous
            moon["source"] = "extra_unpublished_extended"
        else:
            moon = dict(name=name, source="extra_unpublished", cid=None, mpc_id=name, aliases=[],
                        satobs_keys=[], ext_sources=[], n_opp_pub=fit["n_opp"], arc_days_pub=fit["arc_days"])
            catalog["moons"].append(moon)
            by_name[name] = moon
        moon.update(fit)
        for key in ("group", "subgroup"):
            if key in spec:
                moon[key] = spec[key]
        if moon["group"] not in ("Himalia", "Carpo", "Other Prograde", "Ananke", "Carme", "Pasiphae"):
            raise ValueError(f"{name}: invalid irregular group")
        if moon.get("subgroup") is not None and (moon["group"] != "Ananke"
                or moon["subgroup"] not in ANANKE_SUBGROUPS):
            raise ValueError(f"{name}: invalid subgroup")
        check_orbit(moon, catalog["moons"])
        new_aliases = [a for a in aliases if a not in moon["aliases"]]
        moon["aliases"].extend(new_aliases)
        report = dict(public_id=public, credit=args.credit, url=args.url, new_aliases=new_aliases,
                      itf=itf, public_only=not previous and not itf and not args.itf_names,
                      trkSub=sorted({r["trkSub"] for r in rows}), sha256=hashes,
                      received=len(rows), added=len(additions))
        for key in ("itf_rows", "itf_sha256", "seed", "H_V", "group", "subgroup"):
            if key in spec:
                report[key] = spec[key]
        if args.vectors:
            report["vectors_sha256"] = vector_hash
        moon.setdefault("external_updates", []).append(report)
        changed.append(moon)
        print(f"  {moon['group']} · {moon['n_obs']} obs / {moon['n_opp']} oppositions · RMS {moon['rms_2d_arcsec']}″ · peak {moon['max_res_arcsec']}″")
    if not changed:
        return
    with (root / UNC).open("a", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(uncertainties)
    computed = compute_means(changed)
    for mean in computed:
        print(f"  {mean['name']}: bound for 1,000 yr · mean a={mean['a_mean_mkm']} Gm · i_jorb={mean['i_jorb_mean_deg']}°")
    sys.stdout.flush()
    render(root, catalog, master, extras, changed, computed)


def install(root, stage, changes):
    """Files share a filesystem with the stage. Roll back completed replaces on error."""
    backup = stage / "originals"
    for rel in changes:
        (backup / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / rel, backup / rel)
    installed = []
    try:
        for rel in changes:
            os.replace(stage / rel, root / rel)
            installed.append(rel)
    except BaseException:
        for rel in reversed(installed):
            os.replace(backup / rel, root / rel)
        raise


def update(root, args):
    if args.output and args.output.exists():
        raise ValueError("--output must be a new directory")
    with tempfile.TemporaryDirectory(dir=root if args.apply else None) as tmp:
        stage = Path(tmp)
        sources = set(PRODUCTS + INPUTS)
        sources.update(str(p.relative_to(root)) for p in (root / "data/astrometry").glob("*.mpc"))
        original = {}
        for rel in sources:
            (stage / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(root / rel, stage / rel)
            original[rel] = digest(stage / rel)
        build(stage, args)
        changes = [p for p in PRODUCTS if digest(stage / p) != original[p]]
        if not changes:
            print("No new observations; nothing changed.")
            return []
        if any(digest(root / p) != h for p, h in original.items()):
            raise ValueError("Catalog inputs changed during update; please retry")
        if args.apply:
            install(root, stage, changes)
            print(f"Updated {len(changes)} files. Review git diff before committing.")
        elif args.output:
            args.output.mkdir(parents=True)
            for rel in changes:
                (args.output / rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(stage / rel, args.output / rel)
            print(f"Preview: {len(changes)} changed files under {args.output}. No catalog files replaced.")
        else:
            print(f"Dry run: {len(changes)} files would change. Use --output DIR to inspect or --apply to install.")
        return changes


def parser():
    p = argparse.ArgumentParser(description=__doc__, epilog="See EXTERNAL_MOONS.md for naming and metadata examples.")
    p.add_argument("tables", type=Path, nargs="*", help="ADES optical PSV or CSV tables from one report")
    p.add_argument("--credit", required=True, help="source or author for SOURCES.md and viewer links")
    p.add_argument("--url", required=True, help="HTTPS report URL")
    identity = p.add_mutually_exclusive_group(required=True)
    identity.add_argument("--public-names", action="store_true", help="no ITF match: each trkSub is one public candidate ID")
    identity.add_argument("--itf-names", action="store_true", help="each trkSub is already the earliest confirmed ITF name of a separate candidate")
    identity.add_argument("--metadata", type=Path, help="JSON identities, ITF dates, grouping and optional fit inputs")
    p.add_argument("--itf-file", type=Path, help="local MPC80 file for itf_rows in --metadata")
    p.add_argument("--vectors", type=Path, help="alternative Horizons vector .npz for fits outside the bundled interval")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="install after all validation and generation succeeds")
    mode.add_argument("--output", type=Path, help="export proposed changed files into a new directory")
    return p


def main():
    p = parser()
    args = p.parse_args()
    try:
        update(REPO_ROOT.resolve(), args)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
