"""Stage 5 regression tests. No network, fitted-state cache or private astrometry required."""

import importlib.util
import io
import json
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from jovian_moons.config import ASTROMETRY_DIR
from jovian_moons.dynamics import EPOCH_COMMON_JD, JupDynamics
from jovian_moons.mpc import format_mpc80_line, parse_mpc80_file

SCRIPT = Path(__file__).resolve().parents[1] / "pipelines/05_fit_orbits.py"
spec = importlib.util.spec_from_file_location("fit_orbits", SCRIPT)
cli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cli)
BASE = ASTROMETRY_DIR / "jmrd_all_combined.txt"
EXTENDED = ASTROMETRY_DIR / "jmrd_252_extended.txt"


class OrbitLinkageTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dyn = JupDynamics()

    def command(self, *args):
        with (
            patch.object(sys, "argv", [str(SCRIPT), *map(str, args)]),
            redirect_stdout(io.StringIO()),
            redirect_stderr(io.StringIO()),
        ):
            cli.main()

    def test_extended_252_and_duplicate_inputs(self):
        self.assertEqual(len(cli.load_observations([BASE])["JMRD252"]), 13)
        self.assertEqual(
            cli.load_observations([BASE, EXTENDED])["JMRD252"], parse_mpc80_file(EXTENDED)["JMRD252"]
        )
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / "target.json"
            self.command("--target", "JMRD252", "--out-json", output)
            (rec,) = json.loads(output.read_text())
        self.assertEqual((rec["n_obs"], rec["n_opp"]), (27, 4))
        self.assertEqual(rec["group"], "Carme")
        self.assertAlmostEqual(rec["a_mkm"], 23.97, delta=0.01)
        self.assertLess(rec["rms_2d_arcsec"], 0.30)
        self.assertLess(rec["max_res_arcsec"], 1.0)

    def test_three_short_oppositions_against_dop853(self):
        # No well-determined single-opposition seed: three one-day arcs with
        # an 18-year gap. Synthesize with the adaptive, not the grid, integrator.
        state = np.array([0.035, -0.154, -0.052, -0.001236, 0.000045, 0.000340])
        orbit = self.dyn.propagate(EPOCH_COMMON_JD, state, 2452674.0, EPOCH_COMMON_JD, rtol=1e-12, atol=1e-15)
        obs = []
        for day, code in [(52675.0, "304"), (59462.0, "807"), (60647.0, "269")]:
            for dt in [0.15, 0.17, 1.13, 1.15]:
                ra, dec, _ = self.dyn.predict_radec(orbit, day + dt, code)
                obs.append(dict(mjd=day + dt, stn=code, ra=ra, dec=dec))
        fit = self.dyn.fit_multi_opp(obs[::-1])
        self.assertIsNotNone(fit)
        self.assertTrue(fit["elements"]["bound"])
        self.assertLess(fit["max_res"], 0.005)
        np.testing.assert_allclose(fit["y_fit"], state, atol=1e-6)
        self.assertEqual(len(fit["res_arcsec"]), 2 * len(obs))

    def test_station_geometry_and_coverage(self):
        hawaii, _ = self.dyn.obs_ssb_pos(59462.0, "568")
        for site in ("269", "304", "807"):
            chile, _ = self.dyn.obs_ssb_pos(59462.0, site)
            self.assertGreater(np.linalg.norm(hawaii - chile), 5e-5)
        with self.assertRaisesRegex(ValueError, "Unknown MPC observatory"):
            self.dyn.obs_ssb_pos(59462.0, "XXX")
        with self.assertRaisesRegex(ValueError, "outside"):
            self.dyn.fit_multi_opp([dict(mjd=t, ra=1.0, dec=1.0) for t in (52675.0, 52676.0, 63000.0)])

    def test_bad_links_do_not_overwrite_output(self):
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "bad.txt"
            out = Path(tmp) / "orbits.csv"
            out.write_text("previous")
            # Opposite lines of sight cannot belong to a single Jovian moon.
            source.write_text(
                "".join(
                    format_mpc80_line("BAD", t, ra, 0.0, stn="269") + "\n"
                    for t, ra in [(52675.0, 137.0), (52676.0, 137.0), (60647.0, 240.0)]
                )
            )
            for name in ("BAD", "MISSING"):
                with self.assertRaises(SystemExit) as exc:
                    self.command("--input", source, "--target", name, "--out-csv", out)
                self.assertNotEqual(exc.exception.code, 0)
                self.assertEqual(out.read_text(), "previous")
            with source.open("a") as stream:
                stream.write(format_mpc80_line("BAD", 52675.0, 138.0, 0.0, stn="269") + "\n")
            with self.assertRaisesRegex(ValueError, "Conflicting"):
                cli.load_observations([source])
            source.write_text(source.read_text() + "unparseable\n")
            with self.assertRaisesRegex(ValueError, "malformed"):
                cli.load_observations([source])
