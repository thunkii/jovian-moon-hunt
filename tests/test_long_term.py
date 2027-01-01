"""Offline regression tests for catalog irregulars; no prebuilt shared library."""

import json
import shutil
import unittest
from unittest.mock import patch

from jovian_moons.config import REPO_ROOT
from jovian_moons.dynamics import JupDynamics
from jovian_moons.long_term import compute_means, el_to_icrf


def _rows(filename):
    catalog = json.loads((REPO_ROOT / "catalog" / filename).read_text())
    return {row["name"]: row for row in catalog["moons"]}


class LongTermTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.master = _rows("multi_opp_moons_catalog.json")

    def test_convert_ecliptic_to_icrf(self):
        moon = self.master["JMRD227"]
        r, v = el_to_icrf(moon)
        elements = JupDynamics().state_to_elements(r, v)
        for key in ("a_mkm", "e", "i_deg", "om_deg", "w_deg", "M_deg"):
            self.assertAlmostEqual(elements[key], moon[key], places=9)

    @unittest.skipUnless(shutil.which("cc"), "Requires C99 compiler")
    def test_reproduce_catalog(self):
        # Distant retrograde, high-e prograde and close Galilean-perturbed orbits.
        names = ["JMRD227", "JMRD210", "Themisto", "Carpo"]
        expected = _rows("mean_elements_1000yr.json")
        rows = compute_means([self.master[n] for n in names])
        self.assertEqual(rows, [expected[n] for n in names])

    @unittest.skipUnless(shutil.which("cc"), "Requires C99 compiler")
    def test_reject_unstable_batch(self):
        unstable = dict(self.master["JMRD210"], a_mkm=52.5, name="escaping")
        with self.assertRaisesRegex(ValueError, "Unstable.*escaping"):
            compute_means([self.master["Carpo"], unstable])

    def test_validate_before_compilation(self):
        with patch("jovian_moons.long_term.subprocess.run", side_effect=FileNotFoundError):
            self.assertEqual(compute_means([]), [])
            for bad in ({"epoch_jdtdb": 0}, {"group": "Inner"}, {"e": 1.0}, {"w_deg": float("nan")}):
                with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "Carpo"):
                    compute_means([dict(self.master["Carpo"], **bad)])
            with self.assertRaisesRegex(RuntimeError, "compiler"):
                compute_means([self.master["Carpo"]])
