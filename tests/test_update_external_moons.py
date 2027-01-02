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

from jovian_moons.ades_input import mpc_line, read_candidates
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
        self.itf = self.root / "local.mpc"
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
        self.table.write_text(self.header + "\nTestB|CCD|W84|2017-03-25T05:22:03.646563Z|196.8|-5.7|Gaia3|23.8|VR|||\n")
        row = read_candidates(self.table)["TestB"][0]
        self.assertEqual(mpc_line(row, "TestB")[70], "w")
        args.url = "javascript:alert(1)"
        with self.assertRaisesRegex(ValueError, "HTTPS"):
            ext.batches(args)

    def test_itf_selection_and_dates(self):
        self.table.write_text(self.header + "\nTestA|CCD|568|2003-02-01T00:00:00Z|0|2|Gaia3|23|r|||\n")
        first = "     Early  *7C2022 08 30.17940 00 20 47.316+01 07 41.45         24.0 rV     807"
        second = first.replace("*7", " 7").replace(".17940", ".18956")
        later = first.replace("Early  ", "Later77").replace("2022", "2023")
        self.itf.write_text("\r\n".join(["# notes", first.replace("Early", "early"), second,
                                        "     Early9    unrelated", later, first]))
        refs = {"itf_rows": ["Later77", "Early"], "itf": {"Other": "2024-01-01T00:00:00Z"}}
        args = self.args({"TestA": refs}, "--itf-file", str(self.itf))
        (name, _, spec, rows), = ext.batches(args)
        self.assertEqual(name, "Early")  # not the ADES precovery or first file entry
        self.assertEqual(spec["itf"][name], "2022-08-30T04:18:20.2Z")
        self.assertEqual(set(spec["itf"]), {"Early", "Later77", "Other"})
        self.assertEqual(spec["itf_sha256"], ext.digest(self.itf))
        self.assertEqual(len(rows), 4)
        self.assertEqual([mpc_line(r, name) for r in rows[:3]],
                         [f"{name:>12}" + l[12:] for l in (first, second, later)])
        args = self.args({"TestA": {"rows": [], "itf_rows": ["Early"]}}, "--itf-file", str(self.itf))
        args.tables = []
        self.assertEqual(len(ext.batches(args)[0][-1]), 2)

    def test_bad_itf_requests_fail_closed(self):
        self.table.write_text(self.header + "\nTestA|CCD|568|2021-01-01T00:00:00Z|0|2|Gaia3|23|r|||\n")
        good = "     Sample1*7C2022 08 30.17940 00 20 47.316+01 07 41.45         24.0 rV     807"
        self.itf.write_text(good + "\n")
        opt = ("--itf-file", str(self.itf))
        spec = {"TestA": {"itf_rows": ["Sample1"]}}
        with self.assertRaisesRegex(ValueError, "requires --itf-file"):
            ext.batches(self.args(spec))
        for bad, reason in [({"itf": {}}, "requires itf_rows"), ({"itf_rows": "Sample1"}, "must list"),
                            ({"itf_rows": ["Sample"]}, "missing ITF"),
                            ({"itf_rows": ["Sample1", "Sample1"]}, "repeated"),
                            ({"itf_rows": ["Sample1"], "itf": {"Sample1": "2023-01-01T00:00:00Z"}}, "disagrees")]:
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, reason):
                ext.batches(self.args({"TestA": bad}, *opt))
        self.checkout()
        before = self.snapshot()
        for bad in [good[:-1], good.replace("+01 07", "+01 81"), good.replace("7C", "7S"),
                    good.replace("V     ", "VSYNTH"), good.replace("08 30", "02 30")]:
            self.itf.write_text(good + "\n" + bad + "\n")
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "local.mpc:2: Sample1"):
                ext.update(self.root, self.args(spec, *opt, "--apply"))
        self.assertEqual(self.snapshot(), before)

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
        specs["New0"]["itf"] = {"FirstItf": "2019-05-27T00:00:00Z"}
        specs["New0"]["itf_rows"] = ["LateItf"]
        # One ITF-only position and one shared with ADES. Do not transfer
        # uncertainties from the skipped reduction to the ITF measurement.
        self.table.write_text("\n".join([self.header, *rows[12:14]]) + "\n")
        local = [mpc_line(r, "LateItf") for r in read_candidates(self.table)["N0b"]]
        self.itf.write_text("\n".join(local) + "\n")
        self.table.write_text("\n".join([self.header, *rows[:12], *rows[13:-1], rows[0]]) + "\n")
        preview = self.root / "preview"
        changes = ext.update(self.root, self.args(specs, "--itf-file", str(self.itf), "--output", str(preview)))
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
        self.assertEqual(len(correlated), 14)
        new = next(m for m in proposed["moons"] if m["name"] == "FirstItf")
        report = new["external_updates"][0]
        self.assertEqual(report["itf_rows"], ["LateItf"])
        self.assertEqual(report["itf_sha256"], ext.digest(self.itf))
        self.assertEqual(report["added"], 16)
        for rel in changes:
            shutil.copy2(preview / rel, self.root / rel)
        self.assertEqual(ext.update(self.root, self.args(specs, "--itf-file", str(self.itf), "--apply")), [])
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
