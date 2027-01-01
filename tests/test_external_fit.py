"""Offline fits against measured astrometry, without the private linkage workspace."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from jovian_moons.config import EPHEMERIS_DIR, REPO_ROOT
from jovian_moons.external_fit import fit_candidate


class ExternalFitTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        catalog = REPO_ROOT / "catalog"
        master = json.loads((catalog / "multi_opp_moons_catalog.json").read_text())
        cls.records = {m["name"]: m for m in master["moons"]}
        rows = (catalog / "multi_opp_moons_astrometry.mpc").read_text().splitlines()
        cls.arcs = {k: [l for l in rows if l[:12].strip() == k]
                    for k in ("K705520", "j17E09a", "S229424", "j4c1201")}
        cls.lines = cls.arcs["K705520"]
        cls.seed = cls.records["K705520"]["state_icrf_au_au_day"]

    def test_blind_recovery_under_new_eight_character_id(self):
        lines = ["    Trial001" + l[12:] for l in self.lines]
        result = fit_candidate("Trial001", lines)
        json.dumps(result, allow_nan=False)
        ref = self.records["K705520"]
        for k in ("group", "subgroup", "epoch_jdtdb", "n_opp", "n_obs", "arc_days", "date_start",
                  "date_end", "rms_2d_arcsec", "max_res_arcsec", "H_V", "diameter_km", "diameter_src"):
            self.assertEqual(result[k], ref[k], k)
        for k in ("a_mkm", "e", "i_deg", "om_deg", "w_deg", "M_deg", "q_mkm", "Q_mkm", "P_days"):
            self.assertAlmostEqual(result[k], ref[k], delta=1e-4, msg=k)
        np.testing.assert_allclose(result["state_icrf_au_au_day"], self.seed, atol=1e-8)

    def test_existing_candidate_stations_and_curated_subgroup(self):
        for name in ("j17E09a", "S229424", "j4c1201"):
            with self.subTest(name=name):
                ref = self.records[name]
                result = fit_candidate(name, self.arcs[name], previous=ref)
                self.assertEqual(result["subgroup"], ref["subgroup"])
                self.assertEqual(result["n_obs"], ref["n_obs"])
                self.assertAlmostEqual(result["rms_2d_arcsec"], ref["rms_2d_arcsec"], delta=0.001)

    def test_seed_is_corrected_and_missing_photometry_needs_h(self):
        dark = [l[:65] + "      " + l[71:] for l in self.lines]
        for h in (None, float("nan"), -1):
            with self.assertRaisesRegex(ValueError, "H_V"):
                fit_candidate("Trial", dark, h_v=h)
        guess = self.seed.copy()
        guess[0] += 0.00001
        result = fit_candidate("Trial", dark, seed=guess, h_v=18.0)
        np.testing.assert_allclose(result["state_icrf_au_au_day"], self.seed, atol=1e-8)
        self.assertEqual((result["H_V"], result["diameter_km"]), (18.0, 1.67))

    def test_no_clipping_or_antipodal_links_with_seed(self):
        line = self.lines[0]
        # Perturb one RA by a second of time, then use the antipodal direction.
        bad = line[:38] + f"{float(line[38:44]) + 1:06.3f}" + line[44:]
        with self.assertRaisesRegex(ValueError, "bound fit"):
            fit_candidate("Trial", [bad, *self.lines[1:]], seed=self.seed)
        opposite = line[:32] + "01" + line[34:44] + "+" + line[45:]
        with self.assertRaisesRegex(ValueError, "Hill sphere"):
            fit_candidate("Trial", [opposite, *self.lines[1:]], seed=self.seed)

    def test_reject_invalid_arc_station_seed_and_date_limits(self):
        line, *rest = self.lines
        for pattern, arc in (
            ("two oppositions", self.lines[:4]),
            ("duplicate", [line, *self.lines]),
            ("malformed", [line[:32] + "xx" + line[34:], *rest]),
            ("observatory", [line[:77] + "XXX", *rest]),
            ("ephemeris", [line[:15] + "2001 11 01.000000" + line[32:], *rest]),
            ("ephemeris", [line[:15] + "2026 02 24.000000" + line[32:], *rest]),
        ):
            with self.subTest(pattern=pattern), self.assertRaisesRegex(ValueError, pattern):
                fit_candidate("Trial", arc)
        for seed in ([0] * 6, [1] * 5, [float("nan")] * 6, [1e-200] * 6, [0.1] * 6):
            with self.assertRaisesRegex(ValueError, "seed"):
                fit_candidate("Trial", self.lines, seed=seed)

    def test_custom_ephemeris_requires_common_epoch(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "limited.npz"
            with np.load(EPHEMERIS_DIR / "vec0126_ssb.npz") as d:
                data = dict(d)
            for key in ("t_sat", "r_sat"):
                data[key] = data[key][:-80]
            np.savez(path, **data)
            with self.assertRaisesRegex(ValueError, "2025 catalog epoch"):
                fit_candidate("Trial", self.lines, vectors=path)
