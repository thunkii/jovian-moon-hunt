#!/usr/bin/env python3
"""Generate ADES 2022 PSV equivalents for all MPC80 astrometry files.

Converts the 8 MPC80 `.mpc` files in `data/astrometry/` and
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

from jovian_moons.ades import convert_mpc80_file_to_ades_psv, load_our_jmrd_keys

JMRD_DIRECT_FILES = frozenset({
    "additional_moon_links.mpc",
    "jmrd_all_combined.mpc",
    "jmrd_t09_linked_confirmed.mpc",
})


def target_specs(root: Path = ROOT) -> list[tuple[Path, Path, str | frozenset[tuple[str, str]] | None]]:
    """Return ``(source_mpc80, dest_psv, jmrd_override)`` tuples for all repo MPC80 files."""
    jmrd_keys = load_our_jmrd_keys(root / "data" / "astrometry" / "jmrd_all_combined.mpc")
    specs: list[tuple[Path, Path, str | frozenset[tuple[str, str]] | None]] = []
    for src in sorted((root / "data" / "astrometry").glob("*.mpc")):
        override = "direct" if src.name in JMRD_DIRECT_FILES else None
        specs.append((src, src.with_suffix(".psv"), override))
    cat_src = root / "catalog" / "multi_opp_moons_astrometry.mpc"
    specs.append((cat_src, cat_src.with_suffix(".psv"), jmrd_keys))
    return specs


def default_targets(root: Path = ROOT) -> list[tuple[Path, Path]]:
    """Return ``(source_mpc80, dest_psv)`` pairs for all repo MPC80 astrometry files."""
    return [(src, dst) for src, dst, _ in target_specs(root)]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing .psv files match freshly converted output without writing.",
    )
    args = parser.parse_args(argv)

    specs = target_specs(ROOT)
    mismatches: list[str] = []
    total_in = 0
    total_out = 0
    total_pairs = 0
    total_jmrd = 0

    print(f"{'Source':<48} {'Input':>7} {'ADES':>7} {'S/s':>4} {'JMRD':>5}  Columns")
    print("-" * 120)

    for src, dst, override in specs:
        psv_text, cols, stats = convert_mpc80_file_to_ades_psv(src, jmrd_override=override)
        rel_src = src.relative_to(ROOT).as_posix()
        rel_dst = dst.relative_to(ROOT).as_posix()
        total_in += stats["input_records"]
        total_out += stats["output_rows"]
        total_pairs += stats["merged_space_pairs"]
        total_jmrd += stats["jmrd_enriched"]

        print(
            f"{rel_src:<48} {stats['input_records']:>7} {stats['output_rows']:>7} "
            f"{stats['merged_space_pairs']:>4} {stats['jmrd_enriched']:>5}  {','.join(cols)}"
        )

        if args.check:
            if not dst.exists():
                mismatches.append(f"MISSING: {rel_dst}")
            elif dst.read_text(encoding="utf-8") != psv_text:
                mismatches.append(f"DIFF: {rel_dst}")
        else:
            dst.write_text(psv_text, encoding="utf-8", newline="\n")

    print("-" * 120)
    print(f"{'TOTAL (' + str(len(specs)) + ' files)':<48} {total_in:>7} {total_out:>7} {total_pairs:>4} {total_jmrd:>5}")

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
