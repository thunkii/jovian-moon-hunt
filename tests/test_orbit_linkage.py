"""Stage 5 regression tests. No network, fitted-state cache or private astrometry required."""

import csv
import importlib.util
import io
import json
import sys
import unittest
from collections import Counter
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from jovian_moons.config import ASTROMETRY_DIR, ORBITS_DIR, REPO_ROOT, VIZ_DIR
from jovian_moons.dynamics import EPOCH_COMMON_JD, JupDynamics
from jovian_moons.linkage import Linker
from jovian_moons.mpc import format_mpc80_line, parse_mpc80_file, split_oppositions

SCRIPT = Path(__file__).resolve().parents[1] / "pipelines/05_fit_orbits.py"
spec = importlib.util.spec_from_file_location("fit_orbits", SCRIPT)
cli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cli)
BASE = ASTROMETRY_DIR / "jmrd_all_combined.mpc"
LINKS = ASTROMETRY_DIR / "additional_moon_links.mpc"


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
        self.assertEqual(len(cli.load_observations([BASE])["JMRD252"]), 27)
        self.assertEqual(
            cli.load_observations([BASE, LINKS])["JMRD252"], parse_mpc80_file(LINKS)["JMRD252"]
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

    def test_publication_catalog(self):
        info = cli.load_dispositions()
        self.assertEqual(set(info), {f"JMRD{i}" for i in range(201, 266)} | {f"JMRD{i}" for i in range(301, 308)} | {"JMRDS49"})
        self.assertEqual(info["JMRD205"]["alias_of"], "JMRD227")
        self.assertEqual(info["JMRD211"]["alias_of"], "JMRD261")
        self.assertEqual(
            {k: row["alias_of"] for k, row in info.items() if row["status"] == "known"},
            {"JMRD213": "S/2011 J 4", "JMRD221": "S/2021 J 7",
             "JMRD224": "S/2021 J 7", "JMRD265": "S/2021 J 8"},
        )
        obs = cli.load_observations(cli.DEFAULT_INPUTS)
        self.assertEqual(obs["JMRD205"], obs["JMRD227"][:3])
        self.assertEqual(len(parse_mpc80_file(LINKS)), 12)
        catalog = json.loads((ORBITS_DIR / "jmrd_orbits.json").read_text())
        rows = {r["name"]: r for r in catalog}
        self.assertEqual(len(rows), 37)
        self.assertEqual(set(rows), {k for k, v in info.items() if v["group"]})
        self.assertEqual(sum(r["multi_year"] for r in catalog), 34)
        self.assertEqual(sum(r["n_obs"] for r in catalog), 818)
        self.assertEqual(Counter(r["group"] for r in catalog), {"Carme": 26, "Ananke": 5, "Himalia": 2, "Carpo": 1, "Pasiphae": 3})
        for alias, primary in (("JMRD206", "JMRD251"), ("JMRD216", "JMRD304")):
            self.assertNotIn(alias, rows)
            self.assertEqual(rows[primary]["merged_from"], alias)
            for visit in obs[alias]:
                self.assertIn(visit, obs[primary])
        # Imported ITF astrometry reaches 2026; repeated frames (including
        # alternate station codes) must not count as additional observations.
        expected = {
            "JMRD201": (18, 4), "JMRD203": (19, 5), "JMRD214": (23, 9),
            "JMRD231": (20, 6), "JMRD243": (17, 5), "JMRD251": (27, 8),
            "JMRD302": (18, 6), "JMRD303": (15, 5), "JMRD304": (18, 5), "JMRDS49": (21, 6),
        }
        self.assertEqual(set(parse_mpc80_file(ASTROMETRY_DIR / "jmrd_recoveries.mpc")), set(expected))
        self.assertEqual(rows["JMRD214"]["date_end"], "2026-01-20")
        for name, counts in expected.items():
            self.assertEqual((rows[name]["n_obs"], rows[name]["n_opp"]), counts, name)
            limit = {"JMRD214": 0.95, "JMRDS49": 0.80}.get(name, 0.6)
            self.assertLess(rows[name]["max_res_arcsec"], limit, name)
            times = [o["mjd"] for o in obs[name]]
            self.assertTrue(all((b - a) * 86400 > 2 for a, b in zip(times, times[1:])), name)
        self.assertEqual(rows["JMRD204"]["n_opp"], 5)
        self.assertEqual(rows["JMRD210"]["n_opp"], 7)
        self.assertEqual(rows["JMRD210"]["group"], "Carpo")
        self.assertEqual(rows["JMRD227"]["n_opp"], 7)
        self.assertEqual(rows["JMRD234"]["n_opp"], 5)
        self.assertEqual(rows["JMRD238"]["n_opp"], 5)
        self.assertEqual(rows["JMRD257"]["n_opp"], 4)
        self.assertEqual(rows["JMRD257"]["group"], "Ananke")
        self.assertEqual((rows["JMRD301"]["n_opp"], rows["JMRD301"]["n_obs"], rows["JMRD301"]["group"]), (5, 20, "Ananke"))
        self.assertEqual((rows["JMRD306"]["n_opp"], rows["JMRD306"]["n_obs"], rows["JMRD306"]["group"]), (5, 17, "Carme"))
        for name, count in (("JMRD226", 30), ("JMRD241", 26)):
            self.assertEqual((rows[name]["n_obs"], rows[name]["n_opp"]), (count, 5))
            self.assertLess(rows[name]["max_res_arcsec"], 1.0)
        self.assertEqual(rows["JMRD263"]["n_opp"], 4)
        with (ORBITS_DIR / "jmrd_orbits.csv").open() as f:
            table = list(csv.DictReader(f))
        html = (VIZ_DIR / "jupiter_jmrd_3d_orbits.html").read_text()
        payload = json.loads(html.split("const RAW = ")[1].split(";\n", 1)[0])
        self.assertEqual(len(payload["known"]), 115)
        for r, line, moon in zip(catalog, table, payload["jmrd"], strict=True):
            name = r["name"]
            self.assertEqual(r["n_obs"], len(obs[name]))
            self.assertEqual(r["n_opp"], len(split_oppositions(obs[name])))
            self.assertEqual(line["name"], name)
            self.assertEqual(line["fixed_e"], info[name]["fixed_e"])
            self.assertEqual((moon["n"], moon["opp"], moon["g"]), (name, r["n_opp"], r["group"]))
            self.assertEqual(moon.get("fixed_e"), r.get("fixed_e"))
            self.assertEqual(moon.get("alias"), r.get("merged_from"))
        for filename in ("README.md", "SUMMARY.md"):
            doc = (REPO_ROOT / filename).read_text()
            for r in catalog:
                self.assertIn(f"| `{r['name']}` | {r['n_opp']} | {r['arc_days']:.1f} | {r['n_obs']} |", doc)

    def test_merged_extensions(self):
        base = parse_mpc80_file(BASE)
        links = parse_mpc80_file(LINKS)
        historical = parse_mpc80_file(ASTROMETRY_DIR / "jmrd_t09_linked_confirmed.mpc")
        self.assertEqual(links["JMRD241"], base["JMRD241"])
        cfht = [o for o in base["JMRD241"] if o["stn"] == "T14"]
        self.assertEqual(len(cfht), 4)
        self.assertEqual(cfht, [o for o in historical["JMRD241"] if o["stn"] == "T14"])
        subaru = [(int(o["mjd"]), o["stn"]) for o in base["JMRD226"][-4:]]
        self.assertEqual(subaru, [(60646, "T09")] * 2 + [(60647, "T09")] * 2)

    def test_fixed_e_only_for_selected_single_arcs(self):
        obs = cli.load_observations(cli.DEFAULT_INPUTS)
        info = cli.load_dispositions()
        targets = {name for name, row in info.items() if row["fixed_e"]}
        self.assertEqual(targets, {"JMRD237", "JMRD239"})
        for name in targets:
            arc = obs[name]
            e = float(info[name]["fixed_e"])
            fit = Linker(self.dyn, [arc]).fit_fixed_e(e)
            self.assertAlmostEqual(fit["elements"]["e"], e, places=10)
            self.assertTrue(21 < fit["elements"]["a_mkm"] < 25)
            self.assertTrue(160 < fit["elements"]["i_deg"] < 170)
            self.assertLess(fit["rms_2d"], 0.21)
            check = self.dyn.eval_residuals(self.dyn.prep_obs(arc), fit["t0_jd"], fit["y_fit"])
            np.testing.assert_allclose(check, fit["res_arcsec"], atol=0.001)
        with self.assertRaises(ValueError):
            Linker(self.dyn, split_oppositions(obs["JMRD263"])).fit_fixed_e(0.26)

    def test_jmrd210_explicit_galileans_and_dop853(self):
        obs = cli.load_observations(cli.DEFAULT_INPUTS)["JMRD210"]
        fit = self.dyn.fit_multi_opp(obs)
        self.assertIsNotNone(fit)
        self.assertEqual(len(obs), 28)
        self.assertEqual(len(split_oppositions(obs)), 7)
        self.assertTrue(fit["elements"]["bound"])
        self.assertLess(fit["rms_2d"], 0.30)
        self.assertLess(fit["max_res"], 0.60)
        from jovian_moons.dynamics import classify_group
        el = fit["elements"]
        self.assertEqual(classify_group(el["a_mkm"], el["e"], el["i_deg"], "JMRD210"), "Carpo")
        check = self.dyn.eval_residuals(self.dyn.prep_obs(obs), fit["t0_jd"], fit["y_fit"], rtol=1e-12, atol=1e-14)
        np.testing.assert_allclose(check, fit["res_arcsec"], atol=0.005)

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
        gemini, _ = self.dyn.obs_ssb_pos(53474.48, "T15")
        self.assertEqual(gemini.shape, (3,))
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
