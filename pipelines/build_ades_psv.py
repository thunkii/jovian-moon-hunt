#!/usr/bin/env python3
"""Generate ADES 2022 PSV equivalents for all MPC80 astrometry files.

Converts the MPC80 `.mpc` files in `data/astrometry/` and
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

from jovian_moons.ades import convert_mpc80_file_to_ades_psv, load_our_jmrd_keys, load_uncertainty_table

JMRD_DIRECT_FILES = frozenset({
    "additional_moon_links.mpc",
    "jmrd_all_combined.mpc",
    "jmrd_t09_linked_confirmed.mpc",
})


def target_specs(
    root: Path = ROOT,
) -> list[tuple[Path, Path, str | frozenset[tuple[str, str]] | None, dict[tuple[str, str], tuple[str, str, str]] | None]]:
    """Return ``(source_mpc80, dest_psv, jmrd_override, row_uncertainties)`` tuples for all repo MPC80 files."""
    jmrd_keys = load_our_jmrd_keys(root / "data" / "astrometry" / "jmrd_all_combined.mpc")
    unc_path = root / "data" / "astrometry" / "ades_uncertainties.csv"
    unc_table = load_uncertainty_table(unc_path) if unc_path.exists() else {}

    sources = list(sorted((root / "data" / "astrometry").glob("*.mpc")))
    sources.append(root / "catalog" / "multi_opp_moons_astrometry.mpc")
    source_names = {s.name for s in sources}
    unknown = set(unc_table) - source_names
    if unknown:
        raise ValueError(f"ades_uncertainties.csv references unknown target file(s): {sorted(unknown)}")

    specs: list[
        tuple[Path, Path, str | frozenset[tuple[str, str]] | None, dict[tuple[str, str], tuple[str, str, str]] | None]
    ] = []
    for src in sources:
        if src.name in JMRD_DIRECT_FILES:
            override: str | frozenset[tuple[str, str]] | None = "direct"
            row_unc = unc_table.get(src.name)
        elif src.name == "jmrd_recoveries.mpc":
            # Original alias measurements retain their JMRD uncertainties;
            # the independent remeasurements have their own published errors.
            override = jmrd_keys
            row_unc = unc_table.get(src.name)
        elif src.name == "multi_opp_moons_astrometry.mpc":
            override = jmrd_keys
            row_unc = {**unc_table.get("extra_unpublished_moons.mpc", {}),
                       **unc_table.get("jmrd_recoveries.mpc", {})}
        else:
            override = None
            row_unc = unc_table.get(src.name)
        specs.append((src, src.with_suffix(".psv"), override, row_unc))
    return specs


def default_targets(root: Path = ROOT) -> list[tuple[Path, Path]]:
    """Return ``(source_mpc80, dest_psv)`` pairs for all repo MPC80 astrometry files."""
    return [(src, dst) for src, dst, _, _ in target_specs(root)]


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
    total_rms = 0

    print(f"{'Source':<48} {'Input':>7} {'ADES':>7} {'S/s':>4} {'JMRD':>5} {'RMS':>5}  Columns")
    print("-" * 126)

    for src, dst, override, row_unc in specs:
        psv_text, cols, stats = convert_mpc80_file_to_ades_psv(
            src,
            jmrd_override=override,
            row_uncertainties=row_unc,
        )
        rel_src = src.relative_to(ROOT).as_posix()
        rel_dst = dst.relative_to(ROOT).as_posix()
        total_in += stats["input_records"]
        total_out += stats["output_rows"]
        total_pairs += stats["merged_space_pairs"]
        total_jmrd += stats["jmrd_enriched"]
        total_rms += stats["rms_rows"]

        print(
            f"{rel_src:<48} {stats['input_records']:>7} {stats['output_rows']:>7} "
            f"{stats['merged_space_pairs']:>4} {stats['jmrd_enriched']:>5} {stats['rms_rows']:>5}  {','.join(cols)}"
        )

        if args.check:
            if not dst.exists():
                mismatches.append(f"MISSING: {rel_dst}")
            elif dst.read_text(encoding="utf-8") != psv_text:
                mismatches.append(f"DIFF: {rel_dst}")
        else:
            dst.write_text(psv_text, encoding="utf-8", newline="\n")

    print("-" * 126)
    print(
        f"{'TOTAL (' + str(len(specs)) + ' files)':<48} {total_in:>7} {total_out:>7} "
        f"{total_pairs:>4} {total_jmrd:>5} {total_rms:>5}"
    )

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
