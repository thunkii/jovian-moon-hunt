"""Tests for MPC80 -> ADES 2022 PSV conversion and generated `.psv` files."""

from __future__ import annotations

from collections import Counter
import csv
import json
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
    is_our_jmrd_obs,
    iso_to_mjd,
    jmrd_pos_rms,
    mpc80_day_to_iso,
    mpc80_ra_dec_to_deg,
    parse_ades_psv,
    parse_mpc80_lines,
    unpack_mpc80_designation,
)
from pipelines.build_ades_psv import target_specs

EXTRA_PSV = "data/astrometry/extra_unpublished_moons.psv"
CATALOG_PSV = "catalog/multi_opp_moons_astrometry.psv"

# December 2026 baseline. Only the two exports containing external Jovian
# candidates can grow; the same sidecar uncertainties must reach both.
EXPECTED_COUNTS = {
    "data/astrometry/additional_moon_links.psv": 281,
    "data/astrometry/extra_unpublished_moons.psv": 1363,
    "data/astrometry/jmrd_all_combined.psv": 804,
    "data/astrometry/jmrd_t09_linked_confirmed.psv": 67,
    "data/astrometry/outer_extra_moons.psv": 185,
    "data/astrometry/saturn_published_extensions.psv": 203,
    "data/astrometry/subaru_blind_all.psv": 79,
    "data/astrometry/uranus_published_extensions.psv": 20,
    "data/astrometry/jmrd_recoveries.psv": 165,
    "catalog/multi_opp_moons_astrometry.psv": 26020,
}

EXPECTED_JMRD_ENRICHED = {
    "data/astrometry/additional_moon_links.psv": 155,
    "data/astrometry/extra_unpublished_moons.psv": 0,
    "data/astrometry/jmrd_all_combined.psv": 584,
    "data/astrometry/jmrd_t09_linked_confirmed.psv": 67,
    "data/astrometry/outer_extra_moons.psv": 0,
    "data/astrometry/saturn_published_extensions.psv": 0,
    "data/astrometry/subaru_blind_all.psv": 0,
    "data/astrometry/uranus_published_extensions.psv": 0,
    "data/astrometry/jmrd_recoveries.psv": 8,
    "catalog/multi_opp_moons_astrometry.psv": 454,
}

EXPECTED_RMS_ROWS = {
    "data/astrometry/additional_moon_links.psv": 155,
    "data/astrometry/extra_unpublished_moons.psv": 710,
    "data/astrometry/jmrd_all_combined.psv": 574,
    "data/astrometry/jmrd_t09_linked_confirmed.psv": 67,
    "data/astrometry/outer_extra_moons.psv": 119,
    "data/astrometry/saturn_published_extensions.psv": 75,
    "data/astrometry/subaru_blind_all.psv": 0,
    "data/astrometry/uranus_published_extensions.psv": 20,
    "data/astrometry/jmrd_recoveries.psv": 121,
    "catalog/multi_opp_moons_astrometry.psv": 1271,
}

EXPECTED_RMS_CORR_ROWS = {
    "data/astrometry/additional_moon_links.psv": 0,
    "data/astrometry/extra_unpublished_moons.psv": 96,
    "data/astrometry/jmrd_all_combined.psv": 0,
    "data/astrometry/jmrd_t09_linked_confirmed.psv": 0,
    "data/astrometry/outer_extra_moons.psv": 0,
    "data/astrometry/saturn_published_extensions.psv": 6,
    "data/astrometry/subaru_blind_all.psv": 0,
    "data/astrometry/uranus_published_extensions.psv": 3,
    "data/astrometry/jmrd_recoveries.psv": 0,
    "catalog/multi_opp_moons_astrometry.psv": 96,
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

    def test_jmrd_classifier_and_pos_rms(self):
        # Our observations (Gaia3 + per-station RMS)
        t09_ours = "     JMRD203  C2002 01 10.22106406 33 09.870+23 39 08.24         23.6 R      T09"
        t09_i = "     JMRD208 IC2002 01 10.23191306 38 04.307+23 44 06.57         23.8 R      T09"
        t14_2003_v = "     JMRD241  C2003 02 06.41315709 07 40.685+17 19 54.08         24.6 CV     T14"
        t14_2009 = "     JMRD252  C2009 08 22.32184321 24 53.892-15 57 18.88                     T14"
        w84_ours = "     JMRD204 KC2018 05 11.15101415 04 12.540-16 05 57.86                     W84"
        t15_ours = "     JMRD201  C2005 04 14.48089912 53 51.208-03 44 06.91         25.3 r      T15"
        for ln in (t09_ours, t09_i, t14_2003_v, t14_2009, w84_ours, t15_ours):
            self.assertTrue(is_our_jmrd_obs(ln), ln)

        # External / ITF observations must NOT match
        t09_itf = "     JMRD208*5C2024 12 02.58848 04 58 48.515+22 36 54.71         24.0 rV     T09"
        t14_itf5 = "     JMRD223 5C2010 10 02.37590623 46 14.89 -02 59 27.4          23.5 rW     T14"
        t14_itf6 = "     JMRD218 6C2003 02 24.44986208 55 31.56 +18 47 30.4          23.3 rW     T14"
        w84_itf = "     JMRD227 /C2021 08 17.19403322 01 33.54 -14 03 06.9          23.3 iW     W84"
        s568 = "     JMRD236  C2010 09 08.42015 23 56 43.83 -01 43 37.7          23.6 r      568"
        s269 = "     JMRD204 7C2026 01 20.10682 07 15 15.969+22 54 58.18         24.0 rV     269"
        for ln in (t09_itf, t14_itf5, t14_itf6, w84_itf, s568, s269):
            self.assertFalse(is_our_jmrd_obs(ln), ln)

        self.assertEqual(jmrd_pos_rms("T09", 2002), "0.10")
        self.assertEqual(jmrd_pos_rms("T09", 2021), "0.10")
        self.assertEqual(jmrd_pos_rms("T14", 2003), "0.25")
        self.assertEqual(jmrd_pos_rms("T14", 2009), "0.15")
        self.assertEqual(jmrd_pos_rms("W84", 2018), "0.20")
        self.assertEqual(jmrd_pos_rms("T15", 2005), "")


class TestGeneratedAdesPsv(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (ROOT / "data/astrometry/ades_uncertainties.csv").open(encoding="utf-8", newline="") as fh:
            cls.sidecar = list(csv.DictReader(fh))
        imported = [r for r in cls.sidecar if r["source"].startswith("external_")]
        cls.rms_rows = EXPECTED_RMS_ROWS.copy()
        cls.rms_corr_rows = EXPECTED_RMS_CORR_ROWS.copy()
        for path in (EXTRA_PSV, CATALOG_PSV):
            cls.rms_rows[path] += len(imported)
            cls.rms_corr_rows[path] += sum(bool(r["rmsCorr"]) for r in imported)

    def test_target_count_and_freshness(self):
        specs = target_specs(ROOT)
        self.assertEqual(len(specs), 10)
        catalog = json.loads((ROOT / "catalog/multi_opp_moons_catalog.json").read_text())
        added = sum(r["added"] for m in catalog["moons"] for r in m.get("external_updates", []))
        expected = EXPECTED_COUNTS.copy()
        for path in (EXTRA_PSV, CATALOG_PSV):
            expected[path] += added
        self.assertEqual(expected[CATALOG_PSV], catalog["astrometry"]["observations"])
        self.assertEqual({dst.relative_to(ROOT).as_posix() for _, dst, _, _ in specs}, expected.keys())

        for src, dst, override, row_unc in specs:
            rel_dst = dst.relative_to(ROOT).as_posix()
            self.assertTrue(dst.is_file(), f"Missing generated PSV: {rel_dst}")

            raw = dst.read_bytes()
            self.assertFalse(raw.startswith(b"\xef\xbb\xbf"), f"Unexpected BOM in {rel_dst}")
            self.assertNotIn(b"\r", raw, f"Unexpected CR in {rel_dst}")
            self.assertTrue(raw.endswith(b"\n"), f"Missing trailing newline in {rel_dst}")

            expected_text, _, stats = convert_mpc80_file_to_ades_psv(
                src,
                jmrd_override=override,
                row_uncertainties=row_unc,
            )
            self.assertEqual(raw.decode("utf-8"), expected_text, f"Stale PSV file: {rel_dst}")
            self.assertEqual(stats["output_rows"], expected[rel_dst], rel_dst)
            self.assertEqual(stats["jmrd_enriched"], EXPECTED_JMRD_ENRICHED[rel_dst], rel_dst)
            self.assertEqual(stats["rms_rows"], self.rms_rows[rel_dst], rel_dst)

    def test_schema_and_full_round_trip(self):
        for src, dst, override, row_unc in target_specs(ROOT):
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
            enriched_seen = 0
            rms_seen = 0
            rms_corr_seen = 0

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

                yr_s = int(raw_ln[15:19])
                mo_s = int(raw_ln[20:22])
                rms_ra = rec.get("rmsRA", "")
                rms_dec = rec.get("rmsDec", "")
                rms_corr = rec.get("rmsCorr", "")
                self.assertEqual(bool(rms_ra), bool(rms_dec), ctx)
                if rms_ra:
                    rms_seen += 1
                    self.assertGreater(float(rms_ra), 0.0, ctx)
                    self.assertGreater(float(rms_dec), 0.0, ctx)
                if rms_corr:
                    rms_corr_seen += 1
                    self.assertTrue(bool(rms_ra), ctx)
                    self.assertTrue(-1.0 <= float(rms_corr) <= 1.0, ctx)

                row_key = (raw_ln[15:56], raw_ln[77:80])
                if override == "direct":
                    expect_enrich = is_our_jmrd_obs(raw_ln)
                elif isinstance(override, (set, frozenset)):
                    expect_enrich = row_key in override
                else:
                    expect_enrich = False

                unc = row_unc.get(row_key) if row_unc else None
                if unc is not None:
                    self.assertFalse(expect_enrich, ctx)
                    self.assertEqual(rec["astCat"], MPC80_ASTCAT_TO_ADES[raw_ln[71]], ctx)
                    self.assertEqual((rms_ra, rms_dec, rms_corr), unc, ctx)
                elif expect_enrich:
                    enriched_seen += 1
                    expected_rms = jmrd_pos_rms(rec["stn"], yr_s)
                    self.assertEqual(rec["astCat"], "Gaia3", ctx)
                    self.assertEqual(rms_ra, expected_rms, ctx)
                    self.assertEqual(rms_dec, expected_rms, ctx)
                    self.assertEqual(rms_corr, "", ctx)
                else:
                    self.assertEqual(rec["astCat"], MPC80_ASTCAT_TO_ADES[raw_ln[71]], ctx)
                    self.assertEqual(rms_ra, "", ctx)
                    self.assertEqual(rms_dec, "", ctx)
                    self.assertEqual(rms_corr, "", ctx)

                m_iso = ISO_RE.match(rec["obsTime"])
                self.assertIsNotNone(m_iso, ctx)
                _, mo, dy, hh, mm, ss = (int(g) for g in m_iso.groups()[:6])
                self.assertTrue(1 <= mo <= 12 and 1 <= dy <= 31, ctx)
                self.assertTrue(0 <= hh <= 23 and 0 <= mm <= 59 and 0 <= ss <= 59, ctx)

                # Epoch round-trip tolerance matches source day precision.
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

                # ADES photometry is a pair, even for incomplete MPC80 records.
                self.assertEqual(rec.get("mag", ""), raw_ln[65:70].strip(), ctx)
                if rec.get("mag"):
                    self.assertEqual(rec["band"], raw_ln[70].strip() or "UNK", ctx)
                else:
                    self.assertFalse(rec.get("band"), ctx)

                if raw_ln[71] == "g":
                    self.assertEqual(rec["astCat"], "Tyc2", ctx)
                if raw_ln[14] == "A":
                    self.assertEqual(rec["mode"], "PHO", ctx)
                    self.assertEqual(rec["subFrm"], "B1950.0", ctx)
                else:
                    self.assertFalse(rec.get("subFrm"), ctx)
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

            self.assertEqual(enriched_seen, EXPECTED_JMRD_ENRICHED[rel_dst], rel_dst)
            self.assertEqual(rms_seen, self.rms_rows[rel_dst], rel_dst)
            self.assertEqual(rms_corr_seen, self.rms_corr_rows[rel_dst], rel_dst)

    def test_uncertainty_sidecar_count(self):
        rows = [r for r in self.sidecar if not r["source"].startswith("external_")]
        self.assertEqual(len(rows), 1037)
        self.assertTrue(all(r["file"] == "extra_unpublished_moons.mpc" for r in self.sidecar
                            if r["source"].startswith("external_")))
        self.assertEqual(
            dict(Counter(r["file"] for r in rows)),
            {
                "uranus_published_extensions.mpc": 20,
                "outer_extra_moons.mpc": 119,
                "saturn_published_extensions.mpc": 75,
                "extra_unpublished_moons.mpc": 710,
                "jmrd_recoveries.mpc": 113,
            },
        )
        self.assertEqual(sum(1 for r in rows if r["rmsCorr"]), 105)

    def test_saturn_and_uranus_astcat_distributions(self):
        expected = {
            "data/astrometry/extra_unpublished_moons.psv": {
                "Gaia3": 705,
                "Gaia2": 404,
                "USNOA2": 101,
                "Gaia1": 22,
                "PS1_DR2": 7,
                "UNK": 124,
            },
            "data/astrometry/saturn_published_extensions.psv": {
                "Gaia3": 53,
                "Gaia2": 113,
                "USNOA2": 26,
                "USNOA1": 8,
                "UNK": 3,
            },
            "data/astrometry/uranus_published_extensions.psv": {
                "Gaia3": 3,
                "Gaia2": 17,
            },
            "data/astrometry/outer_extra_moons.psv": {
                "Gaia3": 87,
                "PS1_DR2": 2,
                "Gaia2": 18,
                "USNOA2": 48,
                "USNOA1": 10,
                "UNK": 20,
            },
        }
        for rel_path, exp_counts in expected.items():
            _, rows = parse_ades_psv(ROOT / rel_path)
            counts = Counter(r["astCat"] for r in rows)
            if rel_path == EXTRA_PSV:
                self.assertGreaterEqual(counts, Counter(exp_counts), rel_path)
            else:
                self.assertEqual(counts, exp_counts, rel_path)


if __name__ == "__main__":
    unittest.main()
