"""Offline checks; no private astrometry or saved orbit seeds."""
import json
import subprocess
import sys
import unittest
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory

from jovian_moons.config import ASTROMETRY_DIR
from jovian_moons.mpc import parse_mpc80_file
from tools.build_synth import build
from tools.make_synth import MJD_ZERO, prediction_days, read_linkages


LINKS = ASTROMETRY_DIR / "additional_moon_links.mpc"
JMRD252_LINES = [
    ln for ln in LINKS.read_text(encoding="utf-8").splitlines()
    if ln.strip() and ln[0:12].strip() == "JMRD252"
]
JMRD252_TEXT = "\n".join(JMRD252_LINES) + "\n"


class SyntheticTest(unittest.TestCase):
    def test_portable_fit(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            build(root / "make_synth.pyz")
            cmd = [sys.executable, "-I", "make_synth.pyz", "-", "-o", "trial"]
            result = subprocess.run(cmd, cwd=root, input=JMRD252_TEXT.encode("utf-8"), capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            folder = root / "trial/JMRD252"
            obs, synth, mixed = [(folder / f"JMRD252_{kind}.mpc").read_text().splitlines()
                                 for kind in ("observed", "synthetic", "mixed")]
            self.assertCountEqual(obs, JMRD252_LINES)
            self.assertEqual(len(obs), 27)
            self.assertEqual(len(synth), 11)
            self.assertTrue(all(len(l) == 80 and l[65:] == "       Synth500" for l in synth))
            self.assertEqual(mixed, sorted(obs + synth, key=lambda l: l[15:32]))
            parsed = parse_mpc80_file(folder / "JMRD252_synthetic.mpc")["JMRD252"]
            report = json.loads((folder / "fit.json").read_text())
            self.assertEqual(len(parsed), len(synth))
            self.assertEqual(report["observed"], 27)
            self.assertLess(report["observed_rms_arcsec"], .30)
            self.assertTrue(report["elements"]["bound"])
            self.assertIn("2025-01-01", report["dates_utc"])
            with self.assertRaisesRegex(ValueError, "synthetic input"):
                read_linkages("\n".join(mixed))

    def test_grouping_and_dates(self):
        raw = JMRD252_LINES
        second = [f"{'Second':>12}" + line[12:] for line in raw]
        obs, _ = read_linkages("\n".join(raw + second))
        self.assertEqual(set(obs), {"JMRD252", "Second"})
        obs, _ = read_linkages("\n".join(raw + second), target="Second")
        self.assertEqual(list(obs), ["Second"])
        obs, lines = read_linkages("\n".join(raw[:3] + second[3:]), link_as="Trial")
        self.assertEqual([l[12:] for l in lines["Trial"]], [l[12:] for l in raw])
        dates = [date(2025, 1, 5), date(2025, 1, 4)]
        self.assertEqual(prediction_days(obs["Trial"], dates, 7), [(d - MJD_ZERO).days for d in sorted(dates)])
        self.assertEqual(prediction_days(obs["Trial"], None, 7)[0], int(obs["Trial"][0]["mjd"]) - 7)

    def test_reject_bad_input(self):
        first = JMRD252_LINES[0]
        for text in ("", first, first[1:], first + "\n" + first, first[:72] + "Synth500"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_linkages(text)
        with self.assertRaises(ValueError):
            read_linkages(first, link_as="../bad")
