"""Public, offline checks for stage 6 and the checked-in explorer."""
import csv
import json
import subprocess
import sys
import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from jovian_moons.config import ORBITS_DIR, REPO_ROOT, VIZ_DIR


class OrbitViewerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.known = json.loads((ORBITS_DIR / "known_moons_elements.json").read_text())
        cls.jmrd = json.loads((ORBITS_DIR / "jmrd_orbits.json").read_text())
        cls.atlas = json.loads((ORBITS_DIR / "viewer_atlas.json").read_text())
        cls.catalog = json.loads((REPO_ROOT / "catalog/multi_opp_moons_catalog.json").read_text())
        cls.html = (VIZ_DIR / "jupiter_jmrd_3d_orbits.html").read_text(encoding="utf-8")
        cls.payload = json.loads(cls.html.split("const RAW = ")[1].split(";\n", 1)[0])

    def test_rebuild(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "orbits.html"
            subprocess.run([sys.executable, str(REPO_ROOT / "pipelines/06_build_3d_viewer.py"),
                            "--output", str(out)], cwd=tmp, check=True, capture_output=True)
            self.assertEqual(out.read_text(encoding="utf-8"), self.html)
        self.assertIn((VIZ_DIR / "orbital_atlas.js").read_text(encoding="utf-8"), self.html)
        self.assertNotRegex(self.html, r"__[A-Z_]+__")
        self.assertIn('<option value="laplace">Mean · Laplace / Ecliptic</option>', self.html)
        mode_block = self.html.split('id="atlasMode"', 1)[1].split("</select>", 1)[0]
        self.assertTrue(mode_block.lstrip().startswith('aria-label="Orbital elements and reference plane">\n            <option value="laplace">Mean · Laplace / Ecliptic</option>'))
        self.assertNotIn("chkExtraLabels", self.html)
        self.assertNotIn("showExtraLabels", self.html)
        atlas_js = (VIZ_DIR / "orbital_atlas.js").read_text(encoding="utf-8")
        anchors_block = atlas_js.split("const anchors = [", 1)[1].split("];", 1)[0]
        for omitted in ("Iocaste", "Hermippe", "Euporie", "Valetudo"):
            self.assertNotIn(omitted, anchors_block)

    def test_public_roster_and_mean_coverage(self):
        names = {r["name"] for r in self.known + self.jmrd}
        self.assertEqual((len(self.known), len(self.jmrd), len(names)), (115, 37, 152))
        extra = self.atlas["extra_moons"]
        extra_names = {r["name"] for r in extra}
        self.assertEqual(len(extra_names), len(extra))
        self.assertFalse(names & extra_names)
        singles = {r["name"] for r in self.jmrd if not r["multi_year"]}
        self.assertEqual(singles, {"JMRD235", "JMRD237", "JMRD239"})
        self.assertEqual(self.atlas["means"].keys(), (names | extra_names) - singles)
        for key, rows in (("known", self.known), ("jmrd", self.jmrd), ("extra", extra)):
            for m, row in zip(self.payload[key], rows, strict=True):
                self.assertEqual((m["n"], m["g"]), (row["name"], row["group"]))
                if key == "extra":
                    self.assertEqual((m["x"], m["j"], m["my"]), (1, 0, 1))
                    self.assertEqual((m["nobs"], m["opp"]), (row["n_obs"], row["n_opp"]))
                    displayed = {m["n"], *m.get("alias", "").split(", ")}
                    self.assertLessEqual(set(row["aliases"]), displayed, m["n"])
                if m["n"] in singles:
                    self.assertNotIn("mean", m)
                    continue
                ref = self.atlas["means"][m["n"]]
                expected_mean = dict(a=ref["a_mean_mkm"], e=ref["e_mean"],
                                     i=ref["i_ecl_mean_deg"], jorb=ref["i_jorb_mean_deg"],
                                     P=ref["P_mean_days"])
                if "i_eq_mean_deg" in ref:
                    expected_mean["eq"] = ref["i_eq_mean_deg"]
                self.assertEqual(m["mean"], expected_mean)
                if m["g"] in ("Inner", "Galilean"):
                    self.assertIn("eq", m["mean"], m["n"])
        all_rows = {m["n"]: m for m in self.payload["known"] + self.payload["jmrd"] + self.payload["extra"]}
        sg_counts = Counter()
        for m in all_rows.values():
            if "sg" in m:
                self.assertEqual(m["g"], "Ananke", m["n"])
                if m["n"] not in extra_names:
                    sg_counts[m["sg"]] += 1
        self.assertEqual(sg_counts, {"Core Ananke": 16, "Iocaste": 3, "Hermippe": 6, "Euporie": 7})
        self.assertEqual(all_rows["Ananke"]["sg"], "Core Ananke")
        for nm in ("Iocaste", "JMRD251", "JMRD263"):
            self.assertEqual(all_rows[nm]["sg"], "Iocaste", nm)
        overrides = {m["name"]: r["subgroup"] for m in self.catalog["moons"] if m["name"] in extra_names
                     for r in m.get("external_updates", []) if "subgroup" in r}
        for nm in ("Hermippe", "JMRD257", "j4c0371", "j4c1201", "j3135c1"):
            self.assertEqual(all_rows[nm].get("sg"), overrides.get(nm, "Hermippe"), nm)
        for nm in ("Euporie", "Orthosie", "S/2003 J 18", "S/2016 J 1", "S/2017 J 10", "JMRD256", "JMRD301"):
            self.assertEqual(all_rows[nm]["sg"], "Euporie", nm)
        for nm in ("S/2017 J 9", "Helike"):
            self.assertNotIn("sg", all_rows[nm], nm)

    def test_subgroups_agree_across_catalog_and_viewer(self):
        catalog = REPO_ROOT / "catalog"
        expected = {m["n"]: m["sg"] for rows in self.payload.values() for m in rows if m.get("sg")}
        for stem in ("multi_opp_moons_catalog", "mean_elements_1000yr"):
            data = json.loads((catalog / (stem + ".json")).read_text())
            with (catalog / (stem + ".csv")).open(newline="") as f:
                for rows in (data["moons"], csv.DictReader(f)):
                    tags = {m["name"]: m["subgroup"] for m in rows if m["subgroup"]}
                    self.assertEqual(tags, expected, stem)
            if "counts" in data:
                self.assertEqual(data["counts"]["by_subgroup"], Counter(expected.values()))

    def test_catalog_and_sources_files(self):
        cat_dir = REPO_ROOT / "catalog"
        for fn in ("multi_opp_moons_catalog.csv", "multi_opp_moons_catalog.json",
                   "mean_elements_1000yr.csv", "mean_elements_1000yr.json", "MEAN_ELEMENTS_1000YR.md"):
            self.assertTrue((cat_dir / fn).is_file(), fn)
        cat_j = self.catalog
        mean_j = json.loads((cat_dir / "mean_elements_1000yr.json").read_text())
        extras = {m["name"]: (m["group"], m["n_obs"], m["n_opp"]) for m in self.atlas["extra_moons"]}
        total = 115 + 34 + len(extras)  # published, multi-opposition JMRD, external
        baseline = 0
        for m in cat_j["moons"]:
            if m["name"] not in extras:
                self.assertFalse(m.get("external_updates"), m["name"])
                continue
            added = sum(r["added"] for r in m.get("external_updates", []))
            self.assertLessEqual(added, m["n_obs"], m["name"])
            baseline += added < m["n_obs"]
        self.assertEqual(baseline, 66)
        self.assertEqual(cat_j["counts"]["total_confirmed"], total)
        self.assertEqual(mean_j["n_moons"], total)
        for data in (cat_j, mean_j):
            self.assertEqual(len(data["moons"]), total)
            self.assertEqual({m["name"] for m in data["moons"]}, self.atlas["means"].keys())
            self.assertEqual({m["name"]: (m["group"], m["n_obs"], m["n_opp"]) for m in data["moons"]
                              if m["source"] in ("extra_unpublished", "extra_unpublished_extended")}, extras)
            for field in ("source", "group"):
                self.assertEqual(Counter(m[field] for m in data["moons"]), cat_j["counts"]["by_" + field])
        raw_cat = (cat_dir / "multi_opp_moons_catalog.json").read_text()
        for token in ("ITF_moons_2026-12-22", "astrometry_sources.csv"):
            self.assertNotIn(token, raw_cat)
        mpc_path = cat_dir / "multi_opp_moons_astrometry.mpc"
        self.assertTrue(mpc_path.is_file())
        mpc_lines = mpc_path.read_text(encoding="ascii").splitlines()
        self.assertTrue(all(len(l) == 80 for l in mpc_lines))
        from jovian_moons.mpc import parse_mpc80_file
        parsed = parse_mpc80_file(mpc_path)
        expected_ids = {m["mpc_id"] for m in cat_j["moons"] if m["n_obs"]}
        self.assertEqual(set(parsed), expected_ids)
        self.assertEqual(len(expected_ids), total - 8)  # Inner and Galilean moons have no MPC observations
        self.assertEqual(len(expected_ids), cat_j["astrometry"]["objects"])
        self.assertEqual(len(mpc_lines), cat_j["astrometry"]["lines"])
        total_obs = 0
        for m in cat_j["moons"]:
            if not m["n_obs"]:
                continue
            self.assertEqual(len(parsed[m["mpc_id"]]), m["n_obs"], m["name"])
            total_obs += m["n_obs"]
            first_ln = mpc_lines[m["mpc_first_line"] - 1]
            self.assertEqual(first_ln[:12].strip(), m["mpc_id"], m["name"])
        self.assertEqual(total_obs - sum(m["n_obs"] for m in self.atlas["extra_moons"]), 24684)
        self.assertEqual(total_obs, cat_j["astrometry"]["observations"])
        ast_path = REPO_ROOT / "data/astrometry/extra_unpublished_moons.mpc"
        self.assertTrue(ast_path.is_file())
        # Three earlier ITF extensions were published only in the combined
        # catalog. No other candidate measurements should differ across files.
        def positions(lines):
            return Counter((l[:12].strip(), l[15:56], l[77:80]) for l in lines if l[:12].strip() in extras)

        original = ast_path.read_text(encoding="ascii").splitlines()
        self.assertEqual({l[:12].strip() for l in original if l}, extras.keys())
        combined = positions(mpc_lines)
        individual = positions(original)
        self.assertLessEqual(individual, combined)
        missing = Counter(name for name, _, _ in (combined - individual).elements())
        self.assertEqual(missing, Counter(j17W59b=11, j17W29a=4, j17E09a=11))
        sources_md = (REPO_ROOT / "SOURCES.md").read_text(encoding="utf-8")
        for r in self.atlas["extra_moons"]:
            self.assertIn(r["name"], sources_md)

    def test_itf_joint_fit_inputs(self):
        path = REPO_ROOT / "data/astrometry/extra_unpublished_moons.mpc"
        lines = path.read_text(encoding="ascii").splitlines()

        def days(name, month):
            return [l[23:25] for l in lines if l[:12].strip() == name and l[15:22] == month]

        self.assertEqual(days("jcc8sep", "2021 09"), ["05"] * 4 + ["06"] * 2)
        self.assertEqual(days("K1047c8", "2022 10"), ["15"] * 2)
        # Five direct measurements instead of two overlapping stacks, never seven.
        self.assertEqual(days("JMRDS27", "2010 10"), ["02"] * 5)
        self.assertEqual(len(days("JMRDS07", "2010 10")), 9)
        self.assertEqual([l[77:] for l in lines if l[:12].strip() == "K705520"
                          and l[15:25] == "2022 08 30"], ["807", "807"])
        self.assertEqual(days("J4c8", "2010 09"), ["11"] * 3 + ["12"] * 3)

    def test_itf_replacements(self):
        root = REPO_ROOT / "data/astrometry"
        with (root / "itf_replacements.csv").open(newline="") as f:
            replacements = list(csv.DictReader(f))
        with (root / "ades_uncertainties.csv").open(newline="") as f:
            errors = {(r["desig"], r["stn"], r["mpc_key"]): r["source"] for r in csv.DictReader(f)}
        retired = {(r["name"], r["stn"], r["superseded_mpc_key"]) for r in replacements}
        fitted = {(r["name"], r["itf_stn"], r["fitted_mpc_key"]) for r in replacements}
        self.assertEqual((len(retired), len(fitted)), (31, 51))
        self.assertTrue(retired.isdisjoint(errors))
        # Existing ITF rows from Friend keep their own errors, never the stack's.
        self.assertEqual([errors[k] for k in fitted & errors.keys()], ["friend_jw8120c_positions_csv"] * 2)

        def check_positions(*paths):
            positions = Counter((l[:12].strip(), l[77:], l[15:56]) for p in paths
                                for l in p.read_text().splitlines() if l)
            self.assertTrue(retired.isdisjoint(positions))
            self.assertTrue(all(positions[key] == 1 for key in fitted))
            return positions

        check_positions(root / "extra_unpublished_moons.mpc", root / "jmrd_recoveries.mpc")
        master = check_positions(REPO_ROOT / "catalog/multi_opp_moons_astrometry.mpc")
        # The 2003 Subaru repeats S85180 and S85279b retain our T09 reductions.
        for name in ("JMRD251", "JMRD243"):
            self.assertEqual({stn for n, stn, key in master if name == n and key.startswith("2003 02")
                              and stn in {"T09", "568"}}, {"T09"})

    def test_skydex_designations_and_links(self):
        rows = {m["n"]: m for m in self.payload["extra"] + self.payload["jmrd"]}
        aliases = {m["name"]: set(m["aliases"]) - {m["name"]} for m in self.catalog["moons"]}
        # Scope the Skydex checks to the two original reports, not future EMv IDs.
        with (REPO_ROOT / "data/astrometry/ades_uncertainties.csv").open(newline="") as f:
            reports = {r["source"].removeprefix("magvas_"): r["desig"] for r in csv.DictReader(f)
                       if r["source"].startswith("magvas_EMv")}
        self.assertEqual(len(reports), 53)
        for alias, name in reports.items():
            self.assertIn(alias, aliases[name])
            self.assertNotIn(alias, rows)
        recovered = {"jw8120c", "J4c8", "JMRD302", "JMRD203", "JMRD251", "JMRD303",
                     "JMRD201", "JMRDS49", "JMRD214", "JMRD231", "JMRD304", "JMRD243"}
        candidates = set(reports.values()) - recovered
        self.assertEqual(len(candidates), 41)
        added = sum(r["added"] for m in self.catalog["moons"] if m["name"] in candidates
                    for r in m.get("external_updates", []))
        self.assertEqual(sum(rows[n]["nobs"] for n in candidates), 454 + 230 + added)
        for name in candidates | recovered:
            m = rows[name]
            self.assertIn("mean", m, name)
            self.assertEqual(bool(m.get("x")), name in candidates or name in {"jw8120c", "J4c8"}, name)
            displayed = (m.get("desig") or m["alias"]).split(", ")
            self.assertTrue(aliases[name].issubset(displayed), name)
            slug = "jupiter-twelve-moons-longer-paths" if name in recovered else "jupiter-forty-one-moon-candidates"
            self.assertIn("https://skydex.org/" + slug, [link["url"] for link in m["links"]], name)
        self.assertIn("https://skydex.org/jupiter-irregular-moon-candidate-2003-2018",
                      [link["url"] for link in rows["jw8120c"]["links"]])
        self.assertIn("https://sso.fullnode.pro/n-sats/jul0005/",
                      [link["url"] for link in rows["J4c8"]["links"]])
        for name, alias in (("JMRD251", "JMRD206"), ("JMRD304", "JMRD216")):
            self.assertNotIn(alias, rows)
            m = rows[name]
            self.assertIn(alias, (m.get("desig") or m["alias"]).split(", "))

    def test_marker_diameters(self):
        single_h = {}
        for m in self.payload["known"] + self.payload["jmrd"] + self.payload["extra"]:
            self.assertGreater(m["diameter"], 0, m["n"])
            if "r" in m:
                expected = round(2 * m["r"], 1)
            elif m["j"] or m["n"] in single_h:
                hv = m["H"] if m["j"] else single_h[m["n"]]
                expected = round(6645 * 10 ** (-0.2 * hv), 2)
            else:
                expected = self.atlas["means"][m["n"]]["diameter_km"]
            self.assertEqual(m["diameter"], expected, m["n"])

    def test_known_metadata_does_not_imply_a_refit(self):
        metadata = self.atlas["known_metadata"]
        self.assertEqual(set(metadata), {m["name"] for m in self.known} - self.atlas["known_refits"].keys())
        self.assertEqual(len(metadata), 80)
        self.assertEqual(sum(r["n_obs"] or 0 for r in metadata.values()), 22438)
        self.assertEqual({n for n, r in metadata.items() if r["n_opp"] == 1}, set())
        for m in self.payload["known"]:
            if m["n"] not in metadata:
                continue
            ref = metadata[m["n"]]
            self.assertNotIn("fit", m)
            self.assertIsNone(m["rms"])
            self.assertEqual(m["ep"], "2025-01-01")
            self.assertIsNotNone(m["H"])
            self.assertEqual(m["H"], ref["H_V"])
            if m["g"] in ("Galilean", "Inner"):
                for field in ("arc", "nobs", "opp", "span"):
                    self.assertIsNone(m[field])
            else:
                self.assertGreater(m["nobs"], 0)
                self.assertEqual((m["nobs"], m["opp"], m["arc"]),
                                 (ref["n_obs"], ref["n_opp"], ref["arc_days"]))
                self.assertEqual(m["span"], f"{ref['date_start']} to {ref['date_end']}")

    def test_known_orbits_use_all_refits(self):
        fits = self.atlas["known_refits"]
        self.assertLessEqual(fits.keys(), {r["name"] for r in self.known})
        self.assertEqual({n for n, f in fits.items() if f["kind"] == "cleaned"}, {"Hegemone"})
        extended = [f for f in fits.values() if f["kind"] == "extended"]
        self.assertEqual((len(extended), sum(f["n_obs"] for f in extended)), (34, 1408))
        self.assertEqual((fits["Dia"]["n_obs"], fits["Dia"]["n_opp"]), (52, 6))
        for m, base in zip(self.payload["known"], self.known, strict=True):
            source = fits.get(m["n"], base)
            self.assertEqual(m.get("fit"), source.get("kind"))
            for attr, field in (("a", "a_mkm"), ("e", "e"), ("i", "i_deg"), ("om", "om_deg"),
                                ("w", "w_deg"), ("M", "M_deg"), ("P", "P_days")):
                self.assertEqual(m[attr], source[field], (m["n"], field))
            if m["n"] in fits:
                self.assertNotEqual(m["M"], base["M_deg"])
                self.assertEqual((m["nobs"], m["opp"], m["rms"]),
                                 (source["n_obs"], source["n_opp"], source["rms_2d_arcsec"]))
