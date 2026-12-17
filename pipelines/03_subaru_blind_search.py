#!/usr/bin/env python3
"""Stage 3: End-to-end independent blind Subaru Suprime-Cam (2002–2003) search & cross-match.

Complete reproducible workflow (100% independent of any prior JMRD* list):
  1. --query-cadc          Query CADC TAP SUBARUCADC for Jan 2002 & Feb-Mar 2003 Jupiter mosaics.
  2. --fetch-known-ephem   Fetch exact 2002 & 2003 Horizons sky ephemerides for all 107 known irregular moons.
  3. --extract-all         Download SUPA*p.fits.fz from CADC Raven, repair TPV WCS + PHOTZP=0, extract SEP catalogs.
  4. --search              Find moving Jovian-velocity tracklets (L1 triplets, L2/L3 multi-night, L4/L5 high-SNR pairs),
                           reject known moons & optionally vet via IMCCE SkyBoT (--vet-skybot), export MPC80.
  5. --replay-review       Separately replay archived human choices and remeasure Subaru and CFHT visits.
  6. --crossmatch <file>   Post-discovery cross-match of blind candidates against an independent MPC80 list.
"""
import argparse
import csv
import io
import json
import math
import re
import ssl
import sys
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
import certifi
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import ORBITS_DIR, WORK_DIR
from jovian_moons.ephemeris import horizons_query
from jovian_moons.imaging import download_subaru_cadc, query_skybot
from jovian_moons.subaru import REQUIRED_COLUMNS, find_tracks
from jovian_moons.subaru_extraction import extract_subaru_mosaic
from jovian_moons.mpc import format_mpc80_line, parse_mpc80_file

SSL_CTX = ssl.create_default_context(cafile=certifi.where())
CADC_TAP_URL = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def query_cadc_subaru():
    """Query CADC TAP for Jan 2002 and Feb-Mar 2003 Subaru Suprime-Cam calibrated Jupiter frames."""
    adql = """
        SELECT obs_id, target_name, t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, access_url
        FROM ivoa.ObsCore WHERE obs_collection='SUBARUCADC' AND calib_level=2 AND (
        (t_min BETWEEN 52283 AND 52287 AND s_ra BETWEEN 95 AND 106 AND s_dec BETWEEN 20 AND 26) OR
        (t_min BETWEEN 52674 AND 52678 AND s_ra BETWEEN 130 AND 143 AND s_dec BETWEEN 14 AND 22) OR
        (t_min BETWEEN 52703 AND 52707 AND s_ra BETWEEN 128 AND 140 AND s_dec BETWEEN 16 AND 22))
        ORDER BY t_min
    """
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "tsv", "QUERY": adql})
    req = urllib.request.Request(f"{CADC_TAP_URL}?{params}", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as resp:
        rows = csv.DictReader(io.StringIO(resp.read().decode("utf-8-sig")), delimiter="\t")
        selected = [row for row in rows if not row["target_name"].upper().startswith("MACS")]
    if not selected or not all(re.fullmatch(r"SUPA[0-9]+", row["obs_id"]) for row in selected):
        raise ValueError("Invalid or empty Subaru TAP response")
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=rows.fieldnames, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(selected)
    return buf.getvalue()


def fetch_known_ephem_window(cid, name, start, stop, step):
    """Fetch observer (Mauna Kea 568) RA/Dec ephemeris from JPL Horizons for known-moon rejection."""
    mjd0 = datetime(1858, 11, 17)
    txt = horizons_query({
        "format": "text",
        "COMMAND": f"'{cid}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'OBSERVER'",
        "CENTER": "'568'",
        "QUANTITIES": "'1'",
        "ANG_FORMAT": "'DEG'",
        "CSV_FORMAT": "'YES'",
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": f"'{step}'",
    })
    mjds, ras, decs = [], [], []
    in_soe = False
    for ln in txt.splitlines():
        if "$$SOE" in ln:
            in_soe = True
            continue
        if "$$EOE" in ln:
            break
        if not in_soe:
            continue
        p = [x.strip() for x in ln.split(",")]
        if len(p) < 5:
            continue
        dt = datetime.strptime(p[0], "%Y-%b-%d %H:%M")
        mjds.append((dt - mjd0).total_seconds() / 86400.0)
        ras.append(float(p[3]))
        decs.append(float(p[4]))
    expected = (datetime.fromisoformat(stop) - datetime.fromisoformat(start)).days
    if (len(mjds) < 3 or "$$EOE" not in txt or mjds[-1] - mjds[0] != expected
            or not np.all(np.isfinite([ras, decs]))):
        raise ValueError(f"Incomplete Horizons result for {name}: {txt[-240:]}")
    return {"cid": cid, "name": name, "mjd": mjds, "ra": ras, "dec": decs}


def fetch_all_known_0203_ephems(out_path):
    """Fetch Jan 2002 and Feb-Mar 2003 sky ephemerides for all known irregular Jovian moons."""
    known = json.loads((ORBITS_DIR / "known_moons_elements.json").read_text())
    irregs = [(str(m["cid"]), m["name"]) for m in known if m["a_mkm"] >= 2.5]
    windows = [
        ("2002", "2002-01-08", "2002-01-14", "12 h"),
        ("2003", "2003-02-01", "2003-03-15", "2 d"),
    ]
    # JPL asks API clients to submit one request at a time. Resume an
    # interrupted sweep without publishing a partial known-moon veto list.
    partial = out_path.with_suffix(".partial")
    out = json.loads(partial.read_text()) if partial.exists() else {"2002": {}, "2003": {}}
    for tag, start, stop, step in windows:
        for i, (cid, name) in enumerate(irregs, 1):
            if cid not in out[tag]:
                out[tag][cid] = fetch_known_ephem_window(cid, name, start, stop, step)
                tmp = partial.with_suffix(".tmp")
                tmp.write_text(json.dumps(out))
                tmp.replace(partial)
            if i % 10 == 0 or i == len(irregs):
                print(f"  Horizons {tag}: {i}/{len(irregs)}", flush=True)
    partial.replace(out_path)
    return out_path


def known_splines(path):
    if not path.exists():
        print("WARN: no Horizons rejection; use --fetch-known-ephem before --search.")
        return {}
    tables = json.loads(path.read_text())
    return {tag: [(m["name"], CubicSpline(m["mjd"], np.column_stack([m["ra"], m["dec"]]),
                                         extrapolate=False)) for m in moons.values()]
            for tag, moons in tables.items()}


def match_known_moon(track, splines):
    """Run 2: allow larger along-track ephemeris errors only with a close rate match."""
    mid = track["obs"][len(track["obs"]) // 2]
    t, ra, dec = mid["mjd"], mid["ra"], mid["dec"]
    scale = 3600 * math.cos(math.radians(dec))
    best = None
    for name, sky in splines.get("2002" if t < 52500 else "2003", []):
        rm, dm = sky(t)
        sep = math.hypot((ra-rm)*scale, (dec-dm)*3600)
        if not sep <= 150:
            continue
        dra, ddec = (sky(t+0.25/24) - sky(t-0.25/24)) / 0.5
        dv = math.hypot(track["vra"] - dra*scale, track["vdec"] - ddec*3600)
        if (sep <= 20 and dv <= 2.5) or dv <= 0.70:
            if best is None or sep < best["sep_arcsec"]:
                best = dict(name=name, sep_arcsec=sep, dv=dv)
    return best


def passes_review_cuts(track):
    """Run 2 vetting queue: don't send hundreds of marginal 2+1 seeds to IMCCE."""
    obs = track["obs"]
    if not track["layer"].startswith(("L3", "L4")):
        return True
    snr = min(o["snr"] for o in obs)
    spread = np.ptp([o["mag"] for o in obs])
    ratio = max(o["r50_ratio"] for o in obs)
    elong = max(o["elong"] for o in obs)
    if len(obs) == 2:
        return ratio <= 1.42 and elong <= 2 and spread <= 0.45 and snr >= 7 and track["dv_jup"] <= 3.5
    if not 52674 <= obs[0]["mjd"] < 52678:
        return ratio <= 1.5 and elong <= 2.2 and spread <= 0.85 and snr >= 4.5
    return (ratio <= 1.42 and elong <= 2 and spread <= 0.70 and snr >= 4.8
            and track["rms_arcsec"] <= 0.10 and track["dv_jup"] <= 3.3)


def vet_candidates(candidates, wdir):
    """Use one cached cone per exposure and measure separation from each detection."""
    cache = wdir / "skybot"
    cache.mkdir(exist_ok=True)
    groups = defaultdict(list)
    for tr in candidates:
        mid = tr["obs"][len(tr["obs"]) // 2]
        groups[mid["mjd"]].append((tr, mid))
    print(f"Vetting {len(candidates)} candidates ({len(groups)} SkyBoT cones)...", flush=True)

    def check(group):
        t, entries = group
        centers = SkyCoord([(o["ra"], o["dec"]) for _, o in entries], unit="deg")
        ra, dec = centers.ra.deg.mean(), centers.dec.deg.mean()
        radius = 45 + math.ceil(centers.separation(SkyCoord(ra, dec, unit="deg")).arcsec.max())
        path = cache / f"568_{radius}_{t:.6f}_{ra:.6f}_{dec:.6f}.json"
        if path.exists():
            hits = json.loads(path.read_text())
        else:
            hits = query_skybot(t, ra, dec, radius_arcsec=radius, observer="568")
        if hits:
            objects = SkyCoord([h["ra"] for h in hits], [h["dec"] for h in hits], unit=("hourangle", "deg"))
        for (track, _), center in zip(entries, centers):
            sep = center.separation(objects).arcsec if hits else []
            track["skybot"] = [dict(h, sep_arcsec=float(d)) for h, d in zip(hits, sep) if d <= 20]
        if not path.exists():
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(hits))
            tmp.replace(path)

    with ThreadPoolExecutor(max_workers=3) as pool:
        for i, _ in enumerate(pool.map(check, groups.items()), 1):
            if i % 10 == 0:
                print(f"  SkyBoT: {i}/{len(groups)}", flush=True)


def write_candidates(path, candidates):
    lines = []
    for tr in candidates:
        for i, o in enumerate(sorted(tr["obs"], key=lambda o: o["mjd"])):
            stn = o.get("stn", "T09")
            lines.append(format_mpc80_line(
                tr["desig"], o["mjd"], o["ra"], o["dec"], mag=o["mag"],
                band="r" if stn == "T14" else "R", stn=stn,
                discovery=i == 0, survey_precision=True))
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")
    print(f"Wrote {len(candidates)} candidates ({len(lines)} obs) -> {path}")


def inventory(wdir):
    path = wdir / "subaru_frames.tsv"
    if not path.exists():
        raise SystemExit(f"Missing {path}; run --query-cadc first.")
    with path.open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {}
    for row in rows:
        oid = (row.get("obs_id") or row.get("observationID") or "").strip()
        if not re.fullmatch(r"SUPA[0-9]+", oid):
            raise SystemExit(f"Invalid observation ID in {path}: {oid!r}")
        result[oid] = row.get("target_name", "")
    if not result:
        raise SystemExit(f"No Subaru frames listed in {path}")
    return result


def run_blind_search(wdir, vet_skybot=False):
    cat = wdir / "catalogs"
    if (wdir / "subaru_frames.tsv").exists():
        paths = [cat / f"{oid}.npz" for oid in inventory(wdir)]
    else:
        paths = sorted(cat.glob("*.npz"))
    missing = [p.stem for p in paths if not p.exists()]
    if not paths or missing:
        raise SystemExit(f"Missing Subaru catalogs in {cat} ({len(missing)} outstanding); run --extract-all.")
    splines = known_splines(wdir / "known_moons_0203_ephem.json")
    print(f"Searching {len(paths)} Subaru mosaics...", flush=True)
    known, candidates = [], []
    for i, track in enumerate(find_tracks(paths), 1):
        # Historical S0xB numbers are human labels, not discovery order.
        track["desig"] = f"B{i:06d}"
        match = match_known_moon(track, splines)
        if match:
            track["known_moon"] = match
            known.append(track)
        elif passes_review_cuts(track):
            candidates.append(track)
    if vet_skybot:
        vet_candidates(candidates, wdir)
    unknown = [tr for tr in candidates if not tr.get("skybot")]
    vetoed = [tr for tr in candidates if tr.get("skybot")]
    recovered = sorted({tr["known_moon"]["name"] for tr in known})
    print(f"Horizons: {len(known)} tracks ({len(recovered)} distinct moons); SkyBoT vetoes: {len(vetoed)}")
    result = dict(known_recovered=recovered, known_tracks=known, skybot_vetoed=vetoed,
                  unknown_candidates=unknown, skybot_checked=vet_skybot)
    (wdir / "blind_candidates.json").write_text(json.dumps(result, indent=2))
    write_candidates(wdir / "blind_candidates_mpc80.txt", unknown)


def crossmatch_catalogs(blind_path, ref_path, max_sep_same=5.0, max_sep_extrap=10.0):
    """Prefer actual same-exposure coincidences over short linear predictions."""
    blind = parse_mpc80_file(blind_path)
    ref = parse_mpc80_file(ref_path)
    if not blind and Path(blind_path).stat().st_size:
        raise SystemExit(f"No MPC80 observations in {blind_path}")
    if not ref:
        raise SystemExit(f"No MPC80 observations in {ref_path}")
    print(f"Cross-matching {len(blind)} blind candidates ({blind_path}) vs {len(ref)} reference objects ({ref_path})...")
    matches = {}
    for des, obs in sorted(blind.items()):
        # A Jovian moon moves ~40 arcsec in 0.08 d. Compare unpropagated
        # positions only to the same visit, allowing for MPC time rounding.
        direct = []
        predicted = []
        t0, ra0, dec0 = (obs[0][k] for k in ("mjd", "ra", "dec"))
        cosd = math.cos(math.radians(dec0))
        early = [o for o in obs if o["mjd"] <= t0 + 2]
        model = None
        if early[-1]["mjd"] - t0 > 0.01:
            dt = [o["mjd"] - t0 for o in early]
            xy = [[((o["ra"] - ra0 + 180) % 360 - 180) * cosd, o["dec"] - dec0] for o in early]
            model = np.polyfit(dt, np.array(xy) * 3600, 1)
        for other, points in ref.items():
            shared = []
            offsets = []
            for point in points:
                t = point["mjd"]
                if t < t0-1.5 or t > max(t0+1.5, obs[-1]["mjd"]+2/86400):
                    continue
                for o in obs:
                    if abs(t - o["mjd"]) <= 2/86400:
                        dx = ((point["ra"] - o["ra"] + 180) % 360 - 180) * math.cos(math.radians(o["dec"]))
                        sep = math.hypot(dx, point["dec"] - o["dec"]) * 3600
                        shared.append(sep)
                if model is not None and abs(t-t0) <= 1.5:
                    x, y = model[0]*(t-t0) + model[1]
                    dx = ((point["ra"] - ra0 + 180) % 360 - 180)*cosd*3600 - x
                    sep = math.hypot(dx, (point["dec"]-dec0)*3600 - y)
                    offsets.append((sep, other, f"extrap({t-t0:+.2f}d)"))
            # Check *all* shared visits. An accidental pair can have one real
            # moon detection. Never override conflicting measurements with a fit.
            if shared:
                if max(shared) <= max_sep_same:
                    direct.append((min(shared), other, "same-epoch"))
            elif offsets and max(offsets)[0] <= max_sep_extrap:
                predicted.append(min(offsets))
        if direct or predicted:
            sep, other, mode = min(direct or predicted)
            matches[des] = other
            print(f'  MATCH     {des:10s} == {other:10s}  (sep={sep:5.2f}", {mode}, n_blind={len(obs)})')
        else:
            print(f"  UNMATCHED {des:10s}  (n_blind={len(obs)})")
    print(f"\nSummary: {len(matches)}/{len(blind)} blind candidates matched reference list; {len(blind)-len(matches)} unmatched.")
    return matches


def extract(wdir, oid, target, keep_fits):
    if not re.fullmatch(r"SUPA[0-9]+", oid):
        raise SystemExit(f"Invalid Subaru exposure ID: {oid!r}")
    fp = download_subaru_cadc(oid, wdir / "fits")
    out = wdir / "catalogs" / f"{oid}.npz"
    extract_subaru_mosaic(fp, out, obs_id=oid, target=target)
    with np.load(out) as data:
        print(f"Extracted {len(data['ra'])} sources (MJD={data['mjd']:.5f}) -> {out}", flush=True)
    if not keep_fits:
        fp.unlink()


def extract_all(wdir, keep_fits):
    rows = inventory(wdir)
    print(f"Downloading & extracting {len(rows)} Subaru mosaics...")
    failed = []
    for oid, target in rows.items():
        path = wdir / "catalogs" / f"{oid}.npz"
        if path.exists():
            with np.load(path) as data:
                has_time = "mjd" in data or path.with_suffix(".json").is_file()
                if has_time and REQUIRED_COLUMNS.issubset(data.files):
                    continue  # step2 or this version, not the interrupted pipeline
        try:
            extract(wdir, oid, target, keep_fits)
        except Exception as exc:
            print(f"Failed {oid}: {exc}", file=sys.stderr, flush=True)
            failed.append(oid)
    if failed:
        raise SystemExit(f"{len(failed)} extraction failures; rerun --extract-all to retry.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query-cadc", action="store_true", help="Step 1: Query CADC TAP for 2002-2003 Subaru Jupiter frames")
    ap.add_argument("--fetch-known-ephem", action="store_true", help="Step 2: Fetch 2002-2003 Horizons ephemerides for 107 known irregular moons")
    ap.add_argument("--extract-obs", default=None, help="Step 3a: Download & extract a single Subaru obs_id (e.g. SUPA0018418)")
    ap.add_argument("--extract-all", action="store_true", help="Step 3b: Download & extract all frames listed in subaru_frames.tsv")
    ap.add_argument("--keep-fits", action="store_true", help="Keep raw .fits.fz files after extraction (default deletes to save disk)")
    ap.add_argument("--search", action="store_true", help="Step 4: Run blind tracklet search on extracted .npz catalogs")
    ap.add_argument("--vet-skybot", action="store_true", help="Query IMCCE SkyBoT during --search to reject known asteroids")
    ap.add_argument("--replay-review", action="store_true", help="Step 5: Replay archived human choices and measure CFHT extensions after --search")
    ap.add_argument("--crossmatch", default=None, metavar="REF_MPC80", help="Step 6: Cross-match blind MPC80 output against an independent MPC80 file")
    ap.add_argument("--blind-file", default=None, help="Override blind MPC80 input for --crossmatch (default: this run’s reviewed or blind output)")
    ap.add_argument("--work-dir", default=str(WORK_DIR / "subaru_blind"), help="Working directory for FITS, catalogs, and outputs")
    args = ap.parse_args()

    if args.vet_skybot and not args.search:
        ap.error("--vet-skybot requires --search")
    if args.blind_file and not args.crossmatch:
        ap.error("--blind-file requires --crossmatch")
    if not any((args.query_cadc, args.fetch_known_ephem, args.extract_obs, args.extract_all,
                args.search, args.replay_review, args.crossmatch)):
        ap.print_help()
        return
    wdir = Path(args.work_dir)
    if args.query_cadc or args.fetch_known_ephem:
        wdir.mkdir(parents=True, exist_ok=True)
    if args.query_cadc:
        tsv = query_cadc_subaru()
        path = wdir / "subaru_frames.tsv"
        path.write_text(tsv, encoding="utf-8")
        print(f"Saved {len(tsv.splitlines())-1} Subaru Suprime-Cam frames -> {path}")
    if args.fetch_known_ephem:
        fetch_all_known_0203_ephems(wdir / "known_moons_0203_ephem.json")
    if args.extract_obs:
        extract(wdir, args.extract_obs, "", args.keep_fits)
    if args.extract_all:
        extract_all(wdir, args.keep_fits)
    if args.search:
        run_blind_search(wdir, vet_skybot=args.vet_skybot)

    output = wdir / "blind_candidates_mpc80.txt"
    if args.replay_review:
        from jovian_moons.subaru_review import replay_review

        path = wdir / "blind_candidates.json"
        if not path.is_file():
            ap.error(f"Missing {path}; run --search first.")
        result = json.loads(path.read_text())
        # Replaying the historical decisions also requires the three known
        # recoveries and must not depend on today's SkyBoT classifications.
        tracks = result["unknown_candidates"] + result["known_tracks"] + result["skybot_vetoed"]
        reviewed = replay_review(wdir, tracks)
        output = wdir / "reviewed_candidates_mpc80.txt"
        (wdir / "reviewed_candidates.json").write_text(json.dumps(reviewed, indent=2))
        write_candidates(output, reviewed)
    if args.crossmatch:
        blind_file = Path(args.blind_file) if args.blind_file else output
        for path in (blind_file, Path(args.crossmatch)):
            if not path.is_file():
                ap.error(f"Missing MPC80 input: {path}")
        crossmatch_catalogs(blind_file, Path(args.crossmatch))


if __name__ == "__main__":
    main()
