"""Run catalog updates only in a disposable checkout with test-only observations."""
import csv
import json
import os
import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from astropy.time import Time

from jovian_moons.config import REPO_ROOT
from jovian_moons.dynamics import EPOCH_COMMON_JD, JupDynamics
from jovian_moons.long_term import el_to_icrf
from pipelines import update_external_moons as ext


class ExternalUpdateTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.table = self.root / "report.psv"
        self.metadata = self.root / "spec.json"
        self.cli = [str(self.table), "--credit", "Test observers", "--url", "https://example.org/report"]
        self.header = "trkSub|mode|stn|obsTime|ra|dec|astCat|mag|band|rmsRA|rmsDec|rmsCorr"

    def args(self, specs, *other):
        self.metadata.write_text(json.dumps(specs))
        return ext.parser().parse_args([*self.cli, "--metadata", str(self.metadata), *other])

    def checkout(self):
        for rel in (*ext.INPUTS, *ext.PRODUCTS):
            (self.root / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO_ROOT / rel, self.root / rel)
        for path in (REPO_ROOT / "data/astrometry").glob("*.mpc"):
            shutil.copy2(path, self.root / "data/astrometry")

    def snapshot(self):
        return {p: ext.digest(self.root / p) for p in ext.PRODUCTS}

    def test_superseded_stack_replay(self):
        self.checkout()
        # EMv10a: the stack reference falls between the fitted S1011322 and
        # remaining CFHT positions, not within two seconds of either one.
        self.table.write_text(self.header + "\nEMv10a|CCD|T14|2010-09-08T10:45:51.379Z|"
                              "359.3404842|-1.3748736|Gaia3|||||\n")
        args = self.args({"EMv10": {"rows": ["EMv10a"], "target": "S1011322"}}, "--apply")
        before = self.snapshot()
        self.assertEqual(ext.update(self.root, args), [])
        self.assertEqual(before, self.snapshot())

    def test_invalid_mapping_and_untrusted_input(self):
        self.table.write_text(self.header + "\nTestA|CCD|568|2021-01-01T00:00:00Z|0|2|Gaia3|23|r|||\n")
        for spec in ({}, {"TestA": {"itf": {}, "unknown": 1}}, {"TestA": {"rows": ["TestA"]}},
                     {"TestA": {"itf": {"EMv99": "2020-01-02T00:00:00Z"}}},
                     {"TestA": {"itf": {}, "rows": ["TestA", "TestA"]}},
                     {"TestA": {"target": "K705520", "itf": {"New": "2020-01-02T00:00:00Z"}}}):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                ext.batches(self.args(spec))
        args = ext.parser().parse_args([*self.cli, "--public-names"])
        self.assertEqual(ext.batches(args)[0][:2], ("TestA", "TestA"))
        args.url = "javascript:alert(1)"
        with self.assertRaisesRegex(ValueError, "HTTPS"):
            ext.batches(args)

    def test_same_telescope_conflicts_and_known_objects(self):
        line = next(l for l in (REPO_ROOT / ext.EXTRA).read_text().splitlines() if l.endswith("W84"))
        exposures = ext.Exposures({"example": [line]})
        self.assertFalse(exposures.add(line[:77] + "807"))
        with self.assertRaisesRegex(ValueError, "overlaps"):
            exposures.add("       Other" + line[12:])
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            exposures.add(line[:32] + f"{(int(line[32:34]) + 1) % 24:02d}" + line[34:])
        old = next(m for m in ext.read_json(REPO_ROOT / (ext.CAT + ".json"))["moons"] if m["name"] == "Carme")
        with self.assertRaisesRegex(ValueError, "duplicate orbit of Carme"):
            ext.check_orbit(dict(old, name="Other"), [old])

    def test_install_rollback(self):
        stage = self.root / "stage"
        stage.mkdir()
        changes = ("a", "b")
        for p in changes:
            (self.root / p).write_text("old")
            (stage / p).write_text("new")
        replace = os.replace

        def fail_second(src, dst):
            if src == stage / "b":
                raise OSError("test failure")
            replace(src, dst)

        with patch.object(ext.os, "replace", side_effect=fail_second), self.assertRaises(OSError):
            ext.install(self.root, stage, changes)
        self.assertEqual([(self.root / p).read_text() for p in changes], ["old", "old"])

    @unittest.skipUnless(shutil.which("cc"), "1,000-year means require cc")
    def test_preview_add_extend_repeat_and_fail_closed(self):
        self.checkout()
        before = self.snapshot()
        master = self.root / (ext.CAT + ".json")
        initial = ext.read_json(master)
        dyn = JupDynamics()
        specs, rows = {}, []
        # Create two distant controls by changing the mean anomaly, not by
        # relabeling known observations. No test points go in the real catalog.
        for i, ref in enumerate(("K705520", "j2c0091")):
            m = next(m for m in initial["moons"] if m["name"] == ref)
            seed = np.hstack(el_to_icrf(dict(m, M_deg=m["M_deg"] + 25)))
            ev = dyn.propagate(EPOCH_COMMON_JD, seed, 2457600, EPOCH_COMMON_JD)
            specs[f"New{i}"] = {"seed": seed.tolist(), "itf": {}, "rows": [f"N{i}a", f"N{i}b"]}
            for night in (57820, 58330, 58630, 59030):
                for dt in (0, 0.051, 2.01, 2.15):
                    ra, dec, _ = dyn.predict_radec(ev, night + dt, "T09")
                    tag = f"N{i}a" if night < 58630 else f"N{i}b"
                    stamp = Time(night + dt, format="mjd").isot
                    rows.append(f"{tag}|CCD|T09|{stamp}Z|{ra:.7f}|{dec:.7f}|Gaia3|23.7|r|0.3|0.2|-0.01")
        specs["New0"]["itf"] = {"LateItf": "2020-06-30T00:00:00Z", "FirstItf": "2019-05-27T00:00:00Z"}
        self.table.write_text("\n".join([self.header, *rows[:-1], rows[0]]) + "\n")
        preview = self.root / "preview"
        changes = ext.update(self.root, self.args(specs, "--output", str(preview)))
        self.assertEqual(self.snapshot(), before)
        self.assertIn(ext.VIEW, changes)
        old_means = ext.read_json(self.root / (ext.MEAN + ".json"))["moons"]
        new_means = ext.read_json(preview / (ext.MEAN + ".json"))["moons"]
        self.assertEqual(old_means, [m for m in new_means if m["name"] not in ("New1", "FirstItf")])
        proposed = ext.read_json(preview / (ext.CAT + ".json"))
        self.assertEqual(proposed["counts"]["total_confirmed"], len(initial["moons"]) + 2)
        self.assertEqual(proposed["astrometry"]["observations"], initial["astrometry"]["observations"] + 31)
        with (preview / "catalog/tracklet_crosswalk.csv").open() as f:
            ids = {r["tracklet_id"]: (r["moon_name"], r["id_type"]) for r in csv.DictReader(f)}
        self.assertEqual(ids["LateItf"], ("FirstItf", "itf_tracklet"))
        self.assertEqual(ids["New0"], ("FirstItf", "public_id"))
        self.assertEqual(ids["New1"], ("New1", "public_id"))
        self.assertIn("https://example.org/report", (preview / ext.VIEW).read_text())
        psv = (preview / ext.MASTER).with_suffix(".psv").read_text().splitlines()
        correlated = [line for line in psv if "FirstItf" in line and "-0.01" in line]
        self.assertEqual(len(correlated), 16)
        for rel in changes:
            shutil.copy2(preview / rel, self.root / rel)
        # A valid extension followed by a bad object must not install even the extension.
        snapshot = self.snapshot()
        broken = self.header + "\n" + rows[-1] + "\n" + rows[0].replace("N0a", "Fail1").replace("2017-", "2016-")
        self.table.write_text(broken + "\n")
        with self.assertRaisesRegex(ValueError, "two oppositions"):
            ext.update(self.root, self.args({"Later": {"target": "New1", "rows": ["N1b"]},
                                             "Fail1": {"itf": {}}}, "--apply"))
        self.assertEqual(self.snapshot(), snapshot)
        self.table.write_text("\n".join([self.header, rows[-2], rows[-1]]) + "\n")
        args = self.args({"Later": {"target": "New1", "rows": ["N1b"]}}, "--apply")
        ext.update(self.root, args)
        m = next(m for m in ext.read_json(master)["moons"] if m["name"] == "New1")
        self.assertEqual([r["added"] for r in m["external_updates"]], [15, 1])
        self.assertEqual((m["n_obs"], m["n_opp"]), (16, 4))
        after = self.snapshot()
        self.assertEqual(ext.update(self.root, args), [])
        self.assertEqual(self.snapshot(), after)
        with self.assertRaisesRegex(ValueError, "already belongs"):
            ext.update(self.root, self.args({"LateItf": {"target": "New1", "rows": ["N1b"]}}, "--apply"))
        self.assertEqual(self.snapshot(), after)
