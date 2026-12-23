#!/usr/bin/env python3
"""Stage 1: Fetch 2001–2026 JPL Horizons SSB planetary vectors, MPC observatory codes,
and J2000 ecliptic osculating orbital elements for all 115 known Jovian moons."""
import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import EPHEMERIS_DIR, ORBITS_DIR
from jovian_moons.dynamics import classify_group
from jovian_moons.ephemeris import (
    REGULAR_MOONS,
    fetch_moon_elements,
    fetch_mpc_obscodes,
    fetch_planetary_npz,
)

DEFAULT_OBSCODES = ("269", "304", "568", "807", "T09", "T14", "T15", "W84")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--start", default="2001-11-01", help="Vector ephemeris start date (YYYY-MM-DD)")
    ap.add_argument("--stop", default="2026-03-01", help="Vector ephemeris stop date (YYYY-MM-DD)")
    ap.add_argument("--epoch", default="2025-01-01", help="Common osculating element epoch (YYYY-MM-DD)")
    ap.add_argument("--force", action="store_true", help="Overwrite existing ephemeris/catalog files")
    args = ap.parse_args()

    EPHEMERIS_DIR.mkdir(parents=True, exist_ok=True)
    ORBITS_DIR.mkdir(parents=True, exist_ok=True)

    vec_path = EPHEMERIS_DIR / "vec0126_ssb.npz"
    if args.force or not vec_path.exists():
        print(f"Fetching JPL Horizons SSB planetary vectors ({args.start} .. {args.stop})...")
        fetch_planetary_npz(vec_path, start=args.start, stop=args.stop)
        print(f"Saved {vec_path}")
    else:
        print(f"Exists: {vec_path} (use --force to refresh)")

    obs_path = ORBITS_DIR / "mpc_obscodes.json"
    if args.force or not obs_path.exists():
        print(f"Fetching MPC observatory codes {DEFAULT_OBSCODES}...")
        obs = fetch_mpc_obscodes(DEFAULT_OBSCODES)
        missing = set(DEFAULT_OBSCODES) - obs.keys()
        if missing:
            raise RuntimeError(f"Incomplete MPC station table; missing {sorted(missing)}")
        obs_path.write_text(json.dumps(obs, indent=2, sort_keys=True))
        print(f"Saved {len(obs)} observatory codes to {obs_path}")
    else:
        print(f"Exists: {obs_path} (use --force to refresh)")

    km_path = ORBITS_DIR / "known_moons_elements.json"
    if args.force or not km_path.exists():
        # Reuse existing CID list if present, else standard Jupiter satellite ID ranges
        cids = dict(REGULAR_MOONS)
        if km_path.exists():
            for row in json.loads(km_path.read_text()):
                cids[str(row["cid"])] = row.get("name", "")
        else:
            for cid in list(range(506, 573)) + list(range(55501, 55545)):
                cids[str(cid)] = ""

        print(f"Querying JPL Horizons J2000 ecliptic elements for {len(cids)} Jupiter satellite IDs...")
        results = {}
        failed = []
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(fetch_moon_elements, cid, nm, args.epoch): (cid, nm) for cid, nm in cids.items()}
            for fut in as_completed(futs):
                cid, nm = futs[fut]
                try:
                    res = fut.result()
                    if res is not None:
                        res["group"] = classify_group(res["a_mkm"], res["e"], res["i_deg"], res["name"])
                        results[cid] = res
                except Exception:
                    failed.append((cid, nm))

        # Gentle sequential retry for any rate-limited HTTP 503 responses
        for cid, nm in failed:
            time.sleep(0.5)
            try:
                res = fetch_moon_elements(cid, nm, args.epoch)
                if res is not None:
                    res["group"] = classify_group(res["a_mkm"], res["e"], res["i_deg"], res["name"])
                    results[cid] = res
            except Exception as e:
                if nm:
                    print(f"  WARN failed {cid} ({nm}): {e}")

        out = sorted(results.values(), key=lambda x: x["a_mkm"])
        km_path.write_text(json.dumps(out, indent=2))
        print(f"Saved {len(out)} bound known Jovian moons to {km_path}")
    else:
        print(f"Exists: {km_path} (use --force to refresh)")


if __name__ == "__main__":
    main()
