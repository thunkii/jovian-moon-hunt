#!/usr/bin/env python3
"""Generate ADES 2022 PSV equivalents for all MPC80 astrometry files.

Converts the 9 MPC80 `.txt` files in `data/astrometry/` and
`catalog/multi_opp_moons_astrometry.mpc` to sibling `.psv` files without
modifying any source MPC80 file or anything under `data/mpc_submissions/`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from jovian_moons.ades import convert_mpc80_file_to_ades_psv


def default_targets(root: Path = ROOT) -> list[tuple[Path, Path]]:
    """Return ``(source_mpc80, dest_psv)`` pairs for all repo MPC80 astrometry files."""
    sources = sorted((root / "data" / "astrometry").glob("*.txt"))
    sources.append(root / "catalog" / "multi_opp_moons_astrometry.mpc")
    return [(src, src.with_suffix(".psv")) for src in sources]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing .psv files match freshly converted output without writing.",
    )
    args = parser.parse_args(argv)

    targets = default_targets(ROOT)
    mismatches: list[str] = []
    total_in = 0
    total_out = 0
    total_pairs = 0

    print(f"{'Source':<48} {'Input':>7} {'ADES':>7} {'S/s':>4}  Columns")
    print("-" * 110)

    for src, dst in targets:
        psv_text, cols, stats = convert_mpc80_file_to_ades_psv(src)
        rel_src = src.relative_to(ROOT).as_posix()
        rel_dst = dst.relative_to(ROOT).as_posix()
        total_in += stats["input_records"]
        total_out += stats["output_rows"]
        total_pairs += stats["merged_space_pairs"]

        print(
            f"{rel_src:<48} {stats['input_records']:>7} {stats['output_rows']:>7} "
            f"{stats['merged_space_pairs']:>4}  {','.join(cols)}"
        )

        if args.check:
            if not dst.exists():
                mismatches.append(f"MISSING: {rel_dst}")
            elif dst.read_text(encoding="utf-8") != psv_text:
                mismatches.append(f"DIFF: {rel_dst}")
        else:
            dst.write_text(psv_text, encoding="utf-8", newline="\n")

    print("-" * 110)
    print(f"{'TOTAL (' + str(len(targets)) + ' files)':<48} {total_in:>7} {total_out:>7} {total_pairs:>4}")

    if args.check:
        if mismatches:
            print("Check failed:", file=sys.stderr)
            for msg in mismatches:
                print(f"  {msg}", file=sys.stderr)
            return 1
        print("All ADES 2022 PSV files are up to date.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
