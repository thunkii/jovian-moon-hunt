"""Tests for MPC80 -> ADES 2022 PSV conversion and generated `.psv` files."""

from __future__ import annotations

import math
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from jovian_moons.ades import (
    MPC80_ASTCAT_TO_ADES,
    MPC80_MODE_TO_ADES,
    cal_to_mjd,
    convert_mpc80_file_to_ades_psv,
    iso_to_mjd,
    mpc80_day_to_iso,
    mpc80_ra_dec_to_deg,
    parse_ades_psv,
    parse_mpc80_lines,
    unpack_mpc80_designation,
)
from pipelines.build_ades_psv import default_targets

EXPECTED_COUNTS = {
    "data/astrometry/additional_moon_links.psv": 254,
    "data/astrometry/extra_unpublished_moons.psv": 647,
    "data/astrometry/jmrd_252_extended.psv": 27,
    "data/astrometry/jmrd_all_combined.psv": 804,
    "data/astrometry/jmrd_t09_linked_confirmed.psv": 67,
    "data/astrometry/outer_extra_moons.psv": 185,
    "data/astrometry/saturn_published_extensions.psv": 203,
    "data/astrometry/subaru_blind_all.psv": 79,
    "data/astrometry/uranus_published_extensions.psv": 20,
    "catalog/multi_opp_moons_astrometry.psv": 25104,
}

VALID_MODES = set(MPC80_MODE_TO_ADES.values())
VALID_ASTCATS = set(MPC80_ASTCAT_TO_ADES.values())
PERM_ID_RE = re.compile(r"^(Mars|Jupiter|Saturn|Uranus|Neptune) \d{1,3}$")
PROV_ID_RE = re.compile(r"^S/\d{4} [MJSUN] \d+$")
ISO_RE = re.compile(r"^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2})(?:\.(\d+))?Z$")


def _ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    dra = ra1 - ra2
    if dra > 180.0:
        dra -= 360.0
    elif dra < -180.0:
        dra += 360.0
    dra *= math.cos(math.radians(0.5 * (dec1 + dec2)))
    return math.hypot(dra, dec1 - dec2) * 3600.0


class TestAdesHelpers(unittest.TestCase):
    def test_designation_unpacking(self):
        self.assertEqual(unpack_mpc80_designation("J006S       "), ("Jupiter 6", "", ""))
        self.assertEqual(unpack_mpc80_designation("J073S       "), ("Jupiter 73", "", ""))
        self.assertEqual(unpack_mpc80_designation("    SK23S480"), ("", "S/2023 S 48", ""))
        self.assertEqual(unpack_mpc80_designation("    SK23U010"), ("", "S/2023 U 1", ""))
        self.assertEqual(unpack_mpc80_designation("    SK03J040"), ("", "S/2003 J 4", ""))
        # Extended 8-char Saturn candidate IDs must remain trkSub, never provID.
        for raw_id in ("    Sr385319", "    Sa325214", "    Sn015721", "    Sk335617"):
            self.assertEqual(unpack_mpc80_designation(raw_id), ("", "", raw_id.strip()))
        self.assertEqual(unpack_mpc80_designation("     JMRD208"), ("", "", "JMRD208"))
        self.assertEqual(unpack_mpc80_designation("      S8632a"), ("", "", "S8632a"))

    def test_date_rollover_and_precision(self):
        self.assertEqual(mpc80_day_to_iso(2024, 2, "29.999999999"), "2024-03-01T00:00:00.000Z")
        self.assertEqual(mpc80_day_to_iso(2024, 2, "29.99995"), "2024-02-29T23:59:55.7Z")
        self.assertEqual(mpc80_day_to_iso(2024, 2, "29.5000"), "2024-02-29T12:00:00Z")

    def test_ra_wrap_to_zero(self):
        ra_s, dec_s = mpc80_ra_dec_to_deg("23", "59", "59.9999", "-", "00", "00", "00.00")
        self.assertEqual(ra_s, "0.000000")
        self.assertEqual(dec_s, "0.000000")

    def test_pipe_col14_not_emitted_and_orphan_s_raises(self):
        line = 'J006S        |C2012 11 22.30866 04 41 58.59 +21 08 44.0          14.8 Vc81141H06'
        rows, stats = parse_mpc80_lines([line])
        self.assertEqual(stats["output_rows"], 1)
        self.assertEqual(rows[0]["notes"], "")
        self.assertEqual(rows[0]["permID"], "Jupiter 6")
        self.assertEqual(rows[0]["ref"], "81141")
        self.assertEqual(rows[0]["astCat"], "USNOA2")

        orphan = "J013S         s2010 06 21.9490241 + 6893.8941 -  380.4708 -  231.5017   #0CfWC51"
        with self.assertRaises(ValueError):
            parse_mpc80_lines([orphan])


class TestGeneratedAdesPsv(unittest.TestCase):
    def test_target_count_and_freshness(self):
        targets = default_targets(ROOT)
        self.assertEqual(len(targets), 10)
        total_rows = 0

        for src, dst in targets:
            rel_dst = dst.relative_to(ROOT).as_posix()
            self.assertTrue(dst.is_file(), f"Missing generated PSV: {rel_dst}")

            raw = dst.read_bytes()
            self.assertFalse(raw.startswith(b"\xef\xbb\xbf"), f"Unexpected BOM in {rel_dst}")
            self.assertNotIn(b"\r", raw, f"Unexpected CR in {rel_dst}")
            self.assertTrue(raw.endswith(b"\n"), f"Missing trailing newline in {rel_dst}")

            expected_text, _, stats = convert_mpc80_file_to_ades_psv(src)
            self.assertEqual(raw.decode("utf-8"), expected_text, f"Stale PSV file: {rel_dst}")
            self.assertEqual(stats["output_rows"], EXPECTED_COUNTS[rel_dst], rel_dst)
            total_rows += stats["output_rows"]

        self.assertEqual(total_rows, 27390)

    def test_schema_and_full_round_trip(self):
        for src, dst in default_targets(ROOT):
            rel_dst = dst.relative_to(ROOT).as_posix()
            text = dst.read_text(encoding="utf-8")
            lines = text.splitlines()
            self.assertEqual(lines[0], "# version=2022", rel_dst)
            pipe_count = lines[1].count("|")
            for lineno, ln in enumerate(lines[2:], 3):
                self.assertEqual(ln.count("|"), pipe_count, f"{rel_dst}:{lineno}: pipe count mismatch")

            cols, psv_rows = parse_ades_psv(text)
            self.assertEqual(len(cols), pipe_count + 1, rel_dst)

            # Re-parse raw MPC80 directly for independent round-trip check.
            src_lines = [
                ln.rstrip("\r\n")
                for ln in src.read_text(encoding="utf-8").splitlines()
                if ln.strip()
            ]
            src_obs: list[tuple[str, str | None]] = []
            i = 0
            while i < len(src_lines):
                ln = src_lines[i]
                if ln[14] == "S":
                    src_obs.append((ln, src_lines[i + 1]))
                    i += 2
                else:
                    src_obs.append((ln, None))
                    i += 1

            self.assertEqual(len(psv_rows), len(src_obs), rel_dst)

            for row_idx, (rec, (raw_ln, sat_ln)) in enumerate(zip(psv_rows, src_obs)):
                ctx = f"{rel_dst}[{row_idx}]"
                perm_id = rec.get("permID", "")
                prov_id = rec.get("provID", "")
                trk_sub = rec.get("trkSub", "")
                self.assertEqual(sum(bool(x) for x in (perm_id, prov_id, trk_sub)), 1, ctx)
                if perm_id:
                    self.assertRegex(perm_id, PERM_ID_RE, ctx)
                if prov_id:
                    self.assertRegex(prov_id, PROV_ID_RE, ctx)

                self.assertIn(rec["mode"], VALID_MODES, ctx)
                self.assertIn(rec["astCat"], VALID_ASTCATS, ctx)
                self.assertEqual(rec["stn"], raw_ln[77:80].strip(), ctx)

                m_iso = ISO_RE.match(rec["obsTime"])
                self.assertIsNotNone(m_iso, ctx)
                _, mo, dy, hh, mm, ss = (int(g) for g in m_iso.groups()[:6])
                self.assertTrue(1 <= mo <= 12 and 1 <= dy <= 31, ctx)
                self.assertTrue(0 <= hh <= 23 and 0 <= mm <= 59 and 0 <= ss <= 59, ctx)

                # Epoch round-trip tolerance matches source day precision.
                yr_s = int(raw_ln[15:19])
                mo_s = int(raw_ln[20:22])
                day_str = raw_ln[23:32].strip()
                day_dec = len(day_str.split(".")[1]) if "." in day_str else 0
                dt_sec = abs(iso_to_mjd(rec["obsTime"]) - cal_to_mjd(yr_s, mo_s, float(day_str))) * 86400.0
                max_dt = 0.001 if day_dec >= 6 else (0.055 if day_dec == 5 else 0.5)
                self.assertLess(dt_sec, max_dt, f"{ctx}: dt_sec={dt_sec}")

                # Coordinate round-trip tolerance matches source RA/Dec precision.
                ra_deg = float(rec["ra"])
                dec_deg = float(rec["dec"])
                self.assertTrue(0.0 <= ra_deg < 360.0, ctx)
                self.assertTrue(-90.0 <= dec_deg <= 90.0, ctx)

                ra_s_str = raw_ln[38:44].strip()
                dec_s_str = raw_ln[51:56].strip()
                ra_dec = len(ra_s_str.split(".")[1]) if "." in ra_s_str else 0
                dec_dec = len(dec_s_str.split(".")[1]) if "." in dec_s_str else 0
                ra_src = (int(raw_ln[32:34]) + int(raw_ln[35:37]) / 60.0 + float(ra_s_str) / 3600.0) * 15.0
                dec_sgn = -1.0 if raw_ln[44] == "-" else 1.0
                dec_src = dec_sgn * (int(raw_ln[45:47]) + int(raw_ln[48:50]) / 60.0 + float(dec_s_str) / 3600.0)
                sep = _ang_sep_arcsec(ra_deg, dec_deg, ra_src, dec_src)
                max_sep = 0.003 if (ra_dec >= 3 and dec_dec >= 2) else (0.03 if (ra_dec >= 2 and dec_dec >= 1) else 0.3)
                self.assertLess(sep, max_sep, f"{ctx}: sep={sep}")

                # Exact auxiliary field matches.
                self.assertEqual(rec.get("mag", ""), raw_ln[65:70].strip(), ctx)
                self.assertEqual(rec.get("band", ""), raw_ln[70].strip(), ctx)
                self.assertEqual(rec.get("disc", ""), "*" if raw_ln[12] == "*" else "", ctx)
                self.assertEqual(rec.get("ref", ""), raw_ln[72:77].strip(), ctx)

                notes = rec.get("notes", "")
                if notes:
                    self.assertTrue(notes.isascii() and notes.isalpha(), f"{ctx}: non-alpha notes {notes!r}")

                if sat_ln is not None:
                    self.assertEqual(rec.get("sys", ""), "ICRF_KM", ctx)
                    self.assertEqual(rec.get("ctr", ""), "399", ctx)
                    for col, s_slice in (
                        ("pos1", sat_ln[34:45]),
                        ("pos2", sat_ln[46:57]),
                        ("pos3", sat_ln[58:69]),
                    ):
                        expected_pos = s_slice.replace(" ", "").lstrip("+")
                        self.assertEqual(rec.get(col, ""), expected_pos, f"{ctx} {col}")
                        self.assertTrue(math.isfinite(float(rec[col])), f"{ctx} {col}")
                else:
                    for col in ("sys", "ctr", "pos1", "pos2", "pos3"):
                        self.assertEqual(rec.get(col, ""), "", f"{ctx} {col}")


if __name__ == "__main__":
    unittest.main()
