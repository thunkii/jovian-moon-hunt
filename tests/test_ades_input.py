"""Ground-based candidate intake and MPC80 round trips."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from jovian_moons.ades import iso_to_mjd, parse_mpc80_lines
from jovian_moons.ades_input import mpc_line, read_candidates


HEADER = "trkSub|mode|stn|obsTime|ra|dec|astCat"
ROW = "Test42a|CCD|T09|2005-03-11T14:40:13.494Z|197.9489997|-6.0289261|Gaia3"


class TestCandidateInput(unittest.TestCase):
    def read(self, text):
        with TemporaryDirectory() as d:
            path = Path(d) / "in.psv"
            path.write_text(text, encoding="utf-8")
            return read_candidates(path)

    def test_repeated_headers_and_exact_tracklets(self):
        groups = self.read(
            "\ufeff# version=2017\n# observatory\n! mpcCode T09\n\n"
            f"{HEADER}\n{ROW}\n{ROW.replace('42a', '42b')}\n"
            "# version=2022\n  ! line nightly tracklets\n"
            "permID |obsSubID |trkSub |mode|stn|obsTime|ra|dec|rmsRA|rmsDec|rmsCorr|"
            "astCat|mag|rmsMag|band|fltr|photCat|logSNR|seeing|exp|rmsFit|nStars|disc|notes\n"
            "       |frame38+1|Test42a| CCD|T09|2005-03-11T14:40:13.494Z|197.9489997|-6.0289261|"
            "0.150| 0.120 | -0.21 |Gaia3|24.85|0.24|Sr|Rc|Gaia3|0.65|1.12|360|0.009|82|*| K\n"
        )
        self.assertEqual({k: len(v) for k, v in groups.items()}, {"Test42a": 2, "Test42b": 1})
        row = groups["Test42a"][1]
        self.assertEqual(row["obsSubID"], "frame38+1")
        self.assertEqual([row[k] for k in ("rmsRA", "rmsDec", "rmsCorr")], ["0.150", "0.120", "-0.21"])
        line = mpc_line(row, "New12345")
        self.assertEqual(len(line), 80)
        self.assertEqual(line[:15], "    New12345*KC")
        self.assertEqual(line[65:], "24.85rW     T09")
        parsed = parse_mpc80_lines([line])[0][0]
        self.assertEqual(parsed["trkSub"], "New12345")
        self.assertLess(abs(iso_to_mjd(row["obsTime"]) - iso_to_mjd(parsed["obsTime"])) * 86400, .044)
        for axis in ("ra", "dec"):
            self.assertLess(abs(float(row[axis]) - float(parsed[axis])) * 3600, .010)

    def test_csv_rollover_and_blank_photometry(self):
        groups = self.read(
            'trkSub,stn,mode,obsTime,ra,dec,astCat,remarks\n'
            'A1,568,CMO,2024-02-29T23:59:59.9999Z,359.9999999,-89.9999999,UNK,"one, two"\n'
        )
        row = groups["A1"][0]
        self.assertEqual(row["remarks"], "one, two")
        line = mpc_line(row, "A1")
        self.assertEqual(line[14:56], "B2024 03 01.00000000 00 00.000-90 00 00.00")
        self.assertEqual(line[56:], " " * 21 + "568")

    def test_table_errors(self):
        for text, match in [
            ("# version=2030", "unsupported ADES version"),
            (HEADER, "no ADES observations"),
            (HEADER + "|ra", "duplicate"),
            (HEADER + "|raUnit", "unsupported columns"),
            (HEADER.removeprefix("trkSub|"), "missing required columns"),
            (f"{HEADER}\n{ROW}\n{ROW}|extra", "in.psv:3: expected"),
        ]:
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, match):
                self.read(text)

    def test_invalid_values_have_line_context(self):
        defaults = dict(zip(HEADER.split("|"), ROW.split("|")))
        for invalid in [
            {"trkSub": ""}, {"trkSub": "A/B"}, {"trkSub": "SK03J040"}, {"provID": "S/2021 J 7"},
            {"stn": "t09"}, {"mode": "RAD"}, {"sys": "ICRF_KM"}, {"pos1": "1234"},
            {"astCat": "other"}, {"obsTime": "2023-02-29T12:00:00Z"},
            {"obsTime": "2022-01-01T12:00:00"}, {"obsTime": "2022-01-01T24:00:00Z"},
            {"obsTime": "9999-12-31T23:59:59.990Z"},
            {"ra": "360"}, {"ra": "12:20:11"}, {"dec": "-90.1"}, {"dec": "NaN"},
            {"rmsRA": "0.10"}, {"rmsRA": "-1", "rmsDec": ".1"}, {"rmsCorr": "0"},
            {"rmsRA": ".1", "rmsDec": ".1", "rmsCorr": "1.1"}, {"disc": "x"}, {"notes": "KK"},
            {"mag": "24.1"}, {"band": "V"}, {"mag": "inf", "band": "V"}, {"mag": "21", "band": "VR"},
        ]:
            row = defaults | invalid
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, "in.psv:2:"):
                self.read("|".join(row) + "\n" + "|".join(row.values()))

    def test_never_truncate_or_reinterpret_target_name(self):
        row = self.read(f"{HEADER}\n{ROW}")["Test42a"][0]
        for name in ("Longer123", "SK03J040", "A*", ""):
            with self.subTest(name=name), self.assertRaises(ValueError):
                mpc_line(row, name)
