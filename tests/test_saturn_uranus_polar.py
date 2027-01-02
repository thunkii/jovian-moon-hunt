"""Tests for viz/saturn_moons_polar.html, viz/uranus_moons_polar.html, and viz/neptune_moons_polar.html."""
import importlib.util
import json
import math
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SAT_HTML = REPO / "viz/saturn_moons_polar.html"
URA_HTML = REPO / "viz/uranus_moons_polar.html"
NEP_HTML = REPO / "viz/neptune_moons_polar.html"
JUP_TPL = REPO / "viz/template_3d.html"


def extract_payload(html_path: Path):
    text = html_path.read_text(encoding="utf-8")
    assert "__" not in text.replace("__proto__", ""), f"Unreplaced placeholder in {html_path.name}"
    m_cfg = re.search(r"const CONFIG = (\{.*?\});", text)
    m_raw = re.search(r"const RAW = (\{.*?\});", text)
    m_js = re.search(r"<script>\n(.*?)\n</script>", text, re.S)
    assert m_cfg and m_raw and m_js, f"Missing embedded blocks in {html_path.name}"
    return json.loads(m_cfg.group(1)), json.loads(m_raw.group(1)), m_js.group(1)


def extract_jupiter_family_colors():
    text = JUP_TPL.read_text(encoding="utf-8")
    m = re.search(r"const FAMILY_COLORS = (\{.*?\});", text, re.S)
    assert m, "Could not find Jupiter FAMILY_COLORS"
    return dict(re.findall(r'"([^"]+)":\s*\["(#[0-9a-fA-F]{6})",\s*"(#[0-9a-fA-F]{6})"\]', m.group(1))
                and [(k, [c1, c2]) for k, c1, c2 in re.findall(r'"([^"]+)":\s*\["(#[0-9a-fA-F]{6})",\s*"(#[0-9a-fA-F]{6})"\]', m.group(1))])


class SaturnUranusPolarTest(unittest.TestCase):
    def test_small_moon_sizes(self):
        from pipelines import build_saturn_uranus_polar as atlas

        # A tabulated whole-km diameter must not override an independent H.
        size = atlas.published_size("Saturn", "test", "Inuit", None, {"hv": 17.1, "d_km": 2}, [], {})
        self.assertEqual(size["diameter"], 2.53)
        measured = atlas.published_size("Uranus", "test", "Inner", 1.23, None, [], {})
        self.assertEqual(measured["diameter"], 2.46)

        catalog = json.loads((REPO / "catalog/outer_irregular_moons.json").read_text())
        rows = {(m["planet"], m["name"]): m for m in catalog["moons"]}
        for path, planet in ((SAT_HTML, "Saturn"), (URA_HTML, "Uranus")):
            _, raw, _ = extract_payload(path)
            for m in raw["known"] + raw["extra"]:
                self.assertNotIn("radius", m)
                if m["diameter"] >= 20 or m["g"] in ("Inner", "Major"):
                    continue
                row = rows[planet, m["n"]]
                self.assertEqual(m["diameter"], row["diameter_km"])
                if not m["x"] and not m["measured"]:
                    d = 6645 * 10 ** (-m["H"] / 5)
                    self.assertEqual(m["diameter"], round(d, 2))
        self.assertEqual(rows["Uranus", "u24108b"]["diameter_km"], 7.59)

    def test_atlas_counts_and_schema(self):
        cases = [
            (SAT_HTML, 293, 8, {"S8632a", "S5606a", "w525905", "Sr385319", "Sa325214", "Sn015721", "Sk335617", "k065418"}, 30.9, 40, 14),
            (URA_HTML, 29, 4, {"u24108b", "u24112b", "u24112c", "u24116a"}, 33.4, 35, 32),
            (NEP_HTML, 16, 0, set(), 57.5, 80, 32),
        ]
        for html_path, n_known, n_extra, expected_extras, expected_half_hill, expected_limit, expected_cap in cases:
            with self.subTest(html=html_path.name):
                self.assertTrue(html_path.exists())
                cfg, raw, _ = extract_payload(html_path)
                known, extra = raw["known"], raw["extra"]
                self.assertEqual(len(known), n_known)
                self.assertEqual(len(extra), n_extra)
                self.assertEqual({m["n"] for m in extra}, expected_extras)
                self.assertEqual(cfg["halfHill"], expected_half_hill)
                self.assertEqual(cfg["limit"], expected_limit)
                self.assertEqual(cfg["irregularCap"], expected_cap)

                all_moons = known + extra
                names = [m["n"] for m in all_moons]
                self.assertEqual(len(names), len(set(names)), "Duplicate moon names")
                self.assertEqual([m["n"] for m in known], [m["n"] for m in sorted(known, key=lambda m: (m["a"], m["n"]))])
                self.assertEqual([m["n"] for m in extra], [m["n"] for m in sorted(extra, key=lambda m: (m["a"], m["n"]))])

                valid_groups = set(cfg["familyColors"].keys())
                for m in all_moons:
                    self.assertIn(m["g"], valid_groups, f"{m['n']} has invalid group {m['g']}")
                    self.assertTrue(math.isfinite(m["a"]) and 0 < m["a"] < cfg["limit"], f"{m['n']} bad a={m['a']}")
                    self.assertTrue(math.isfinite(m["e"]) and 0 <= m["e"] < 1.0, f"{m['n']} bad e={m['e']}")
                    for ikey in ("i", "porb", "ecl"):
                        self.assertTrue(
                            math.isfinite(m[ikey]) and 0 <= m[ikey] <= 180.0,
                            f"{m['n']} bad {ikey}={m[ikey]}",
                        )
                    self.assertTrue(math.isfinite(m["P"]) and m["P"] > 0, f"{m['n']} bad P={m['P']}")
                    self.assertTrue(
                        math.isfinite(m["diameter"]) and m["diameter"] > 0,
                        f"{m['n']} bad diameter={m['diameter']}",
                    )
                    self.assertIsNotNone(m.get("H"), f"{m['n']} missing H")
                    self.assertTrue(math.isfinite(m["H"]), f"{m['n']} bad H={m['H']}")

                for m in extra:
                    self.assertEqual(m["x"], 1)
                    self.assertTrue(m.get("links"))
                    self.assertTrue(all(ln.get("url", "").startswith("https://") for ln in m["links"]))
                    self.assertGreater(m["nobs"], 0)
                    self.assertGreaterEqual(m["opp"], 2)
                    self.assertGreater(m["arc"], 0)
                    self.assertTrue(math.isfinite(m["rms"]) and m["rms"] < 1.0)
                    self.assertIn(" to ", m["span"])

    def test_saturn_extra_families_and_groups(self):
        cfg, raw, _ = extract_payload(SAT_HTML)
        by_name = {m["n"]: m for m in raw["known"] + raw["extra"]}
        self.assertEqual(cfg["subgroups"]["Norse"], ["Narvi", "Skathi", "Kari", "Mundilfari", "Phoebe"])
        for m in raw["known"] + raw["extra"]:
            if m["g"] == "Norse":
                self.assertIn(m.get("sg"), {"Narvi", "Skathi", "Kari", "Mundilfari", "Phoebe"}, m["n"])
        self.assertEqual(by_name["S8632a"]["g"], "Norse")
        self.assertEqual(by_name["S8632a"]["sg"], "Skathi")
        self.assertTrue(149 <= by_name["S8632a"]["i"] <= 152)
        self.assertTrue(by_name["S8632a"]["note"].startswith("Public candidate S8632a"))
        self.assertEqual(by_name["S5606a"]["g"], "Gallic")
        self.assertIn("S-1567BD", by_name["S5606a"]["alias"])
        self.assertTrue(35 <= by_name["S5606a"]["i"] <= 40)
        self.assertEqual(by_name["S5606a"]["note"], "Public candidate S-1567BD (MoonSearch; Anton Sibilev).")
        self.assertIn("MoonSearch S-1567BD", [ln["label"] for ln in by_name["S5606a"]["links"]])
        self.assertEqual(by_name["w525905"]["g"], "Norse")
        self.assertEqual(by_name["w525905"]["sg"], "Mundilfari")
        self.assertIn("S-D9FEAB", by_name["w525905"]["alias"])
        self.assertTrue(159 <= by_name["w525905"]["i"] <= 163)
        self.assertEqual(by_name["w525905"]["note"], "Public candidate S-D9FEAB (MoonSearch; Anton Sibilev).")
        self.assertIn("MoonSearch S-D9FEAB", [ln["label"] for ln in by_name["w525905"]["links"]])
        self.assertEqual(by_name["Sk335617"]["g"], "Gallic")
        self.assertIn("S-6F39B6", by_name["Sk335617"]["alias"])
        self.assertTrue(35 <= by_name["Sk335617"]["i"] <= 39)
        self.assertEqual(by_name["Sk335617"]["note"], "Public candidate S-6F39B6 (MoonSearch; Anton Sibilev).")
        self.assertIn("MoonSearch S-6F39B6", [ln["label"] for ln in by_name["Sk335617"]["links"]])
        self.assertEqual(by_name["k065418"]["g"], "Norse")
        self.assertEqual(by_name["k065418"]["sg"], "Mundilfari")
        self.assertIn("S-5C5D4E", by_name["k065418"]["alias"])
        self.assertTrue(167 <= by_name["k065418"]["i"] <= 171)
        self.assertEqual(by_name["k065418"]["note"], "Public candidate S-5C5D4E (MoonSearch; Anton Sibilev).")
        self.assertIn("MoonSearch S-5C5D4E", [ln["label"] for ln in by_name["k065418"]["links"]])
        for nm, url in (
            ("Sr385319", "https://skydex.org/saturn-irregular-moon-candidate-2019-2023"),
            ("Sa325214", "https://skydex.org/saturn-irregular-moon-candidate-b-2005-2023"),
            ("Sn015721", "https://skydex.org/saturn-irregular-moon-candidate-c-2004-2023"),
        ):
            self.assertEqual(by_name[nm]["g"], "Norse", nm)
            self.assertEqual(by_name[nm]["sg"], "Mundilfari", nm)
            self.assertTrue(by_name[nm]["note"].startswith(f"Public candidate {nm}"), nm)
            self.assertEqual([ln["url"] for ln in by_name[nm]["links"]], [url], nm)
            self.assertNotIn("alias", by_name[nm], nm)
        for nm in ("Phoebe", "Ymir"):
            self.assertEqual(by_name[nm]["sg"], "Phoebe", nm)
        for nm in ("Mundilfari", "S/2006 S 22", "S/2019 S 21", "S/2023 S 48", "w525905"):
            self.assertEqual(by_name[nm]["sg"], "Mundilfari", nm)
        for nm in ("Kari", "S/2019 S 19"):
            self.assertEqual(by_name[nm]["sg"], "Kari", nm)
        for nm in ("Skathi", "Hyrrokkin", "S/2020 S 17", "S8632a"):
            self.assertEqual(by_name[nm]["sg"], "Skathi", nm)
        for nm in ("Narvi", "Bestla", "S/2019 S 11", "S/2023 S 52"):
            self.assertEqual(by_name[nm]["sg"], "Narvi", nm)
        self.assertEqual(by_name["S/2004 S 24"]["g"], "Other Prograde")
        self.assertEqual(by_name["S/2009 S 1"]["g"], "Inner")
        self.assertEqual(by_name["S/2009 S 2"]["g"], "Inner")
        self.assertNotIn("alias", by_name["S/2009 S 1"])
        self.assertNotIn("alias", by_name["S/2009 S 2"])
        self.assertEqual(by_name["S/2009 S 1"]["ep"], "2009-07-26")
        self.assertEqual(by_name["S/2009 S 2"]["ep"], "2009-02-26")
        self.assertEqual(by_name["Phoebe"]["g"], "Norse")
        self.assertEqual(by_name["Phoebe"]["H"], 6.89)
        self.assertEqual(by_name["Titan"]["g"], "Major")
        self.assertEqual(by_name["Titan"]["H"], -1.28)
        self.assertEqual(by_name["Telesto"]["H"], 8.9)
        self.assertTrue(8.5 < by_name["Pan"]["H"] < 9.5)
        self.assertTrue(by_name["Titan"]["measured"])
        self.assertEqual(by_name["Kiviuq"]["g"], "Inuit")
        self.assertEqual(by_name["Kiviuq"]["sg"], "Kiviuq")
        self.assertEqual(by_name["Siarnaq"]["g"], "Inuit")
        self.assertEqual(by_name["Siarnaq"]["sg"], "Siarnaq")
        self.assertEqual(by_name["Paaliaq"]["g"], "Inuit")
        self.assertEqual(by_name["Paaliaq"]["sg"], "Paaliaq")

    def test_uranus_tilt_and_extra_families(self):
        _, raw, _ = extract_payload(URA_HTML)
        by_name = {m["n"]: m for m in raw["known"] + raw["extra"]}
        self.assertLess(by_name["Miranda"]["i"], 5.0)
        self.assertTrue(90.0 <= by_name["Miranda"]["porb"] <= 105.0)
        self.assertTrue(90.0 <= by_name["Miranda"]["ecl"] <= 105.0)
        self.assertEqual(by_name["Margaret"]["g"], "Margaret")
        self.assertLess(by_name["Margaret"]["i"], 90.0)
        self.assertEqual(by_name["u24108b"]["g"], "Caliban")
        self.assertEqual(by_name["u24108b"]["alias"], "D101")
        self.assertIn("100,000-yr N-body", URA_HTML.read_text(encoding="utf-8"))
        self.assertEqual(by_name["u24108b"]["e"], 0.2091)
        self.assertEqual(by_name["u24112b"]["e"], 0.2230)
        self.assertEqual(by_name["u24112b"]["g"], "Caliban")
        self.assertEqual(by_name["u24112c"]["g"], "Other Retrograde")
        self.assertEqual(by_name["u24116a"]["g"], "Other Retrograde")
        self.assertEqual(by_name["S/2023 U 1"]["g"], "Caliban")
        self.assertEqual(by_name["S/2025 U 1"]["g"], "Inner")
        self.assertEqual(by_name["Umbriel"]["H"], 2.1)

    def test_neptune_families_and_tilt(self):
        _, raw, _ = extract_payload(NEP_HTML)
        by_name = {m["n"]: m for m in raw["known"]}
        self.assertEqual(by_name["Triton"]["g"], "Major")
        self.assertEqual(by_name["Triton"]["H"], -1.24)
        self.assertTrue(by_name["Triton"]["measured"])
        self.assertGreater(by_name["Triton"]["i"], 150.0)
        self.assertGreater(by_name["Triton"]["porb"], 135.0)
        self.assertGreater(by_name["Triton"]["ecl"], 135.0)
        self.assertEqual(by_name["Nereid"]["g"], "Nereid")
        self.assertEqual(by_name["Nereid"]["H"], 4.0)
        self.assertEqual(by_name["Halimede"]["g"], "Halimede")
        self.assertEqual(by_name["Sao"]["g"], "Sao")
        self.assertEqual(by_name["Laomedeia"]["g"], "Sao")
        self.assertEqual(by_name["S/2002 N 5"]["g"], "Sao")
        self.assertEqual(by_name["Psamathe"]["g"], "Neso")
        self.assertEqual(by_name["Neso"]["g"], "Neso")
        self.assertEqual(by_name["S/2021 N 1"]["g"], "Neso")
        for nm in ("Naiad", "Thalassa", "Despina", "Galatea", "Larissa", "Hippocamp", "Proteus"):
            self.assertEqual(by_name[nm]["g"], "Inner")
            self.assertTrue(25.0 <= by_name[nm]["porb"] <= 33.0, f"{nm} porb={by_name[nm]['porb']}")
            self.assertTrue(25.0 <= by_name[nm]["ecl"] <= 34.0, f"{nm} ecl={by_name[nm]['ecl']}")

    def test_distinct_irregular_colors_across_planets(self):
        regular = {"Galilean", "Major", "Inner"}
        jup_colors = extract_jupiter_family_colors()
        sat_cfg, _, _ = extract_payload(SAT_HTML)
        ura_cfg, _, _ = extract_payload(URA_HTML)
        nep_cfg, _, _ = extract_payload(NEP_HTML)
        seen = {}
        for planet, colors in [
            ("Jupiter", jup_colors),
            ("Saturn", sat_cfg["familyColors"]),
            ("Uranus", ura_cfg["familyColors"]),
            ("Neptune", nep_cfg["familyColors"]),
        ]:
            for grp, pair in colors.items():
                if grp in regular:
                    continue
                for hexcol in pair:
                    norm = hexcol.lower()
                    if norm in seen:
                        prev_p, prev_g = seen[norm]
                        self.fail(f"Duplicate irregular color {norm}: {planet}/{grp} and {prev_p}/{prev_g}")
                    seen[norm] = (planet, grp)

    def test_embedded_js_syntax(self):
        if not shutil.which("node"):
            self.skipTest("node not installed")
        for html_path in (SAT_HTML, URA_HTML, NEP_HTML):
            with self.subTest(html=html_path.name):
                _, _, js = extract_payload(html_path)
                with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as tf:
                    tf.write(js)
                    tmp = Path(tf.name)
                try:
                    res = subprocess.run(["node", "--check", str(tmp)], capture_output=True, text=True)
                    self.assertEqual(res.returncode, 0, f"JS syntax error in {html_path.name}: {res.stderr}")
                finally:
                    tmp.unlink(missing_ok=True)

    def test_callout_labels_no_overlap(self):
        W = 1080
        for html_path in (SAT_HTML, URA_HTML, NEP_HTML):
            with self.subTest(html=html_path.name):
                cfg, raw, _ = extract_payload(html_path)
                by_name = {m["n"]: m for m in raw["known"] + raw["extra"]}
                for small in (False, True):
                    H = 708 if small else 628
                    cy = 558 if small else 525
                    R = 460 if small else 484
                    fs = 28 if small else 16
                    unit = R / cfg["limit"]
                    boxes = []
                    hy = cy - cfg["halfHill"] * unit - (18 if small else 13)
                    hw = fs * len("½ Hill radius") * 0.30
                    boxes.append(("½ Hill radius", [W / 2 - hw, hy - fs, W / 2 + hw, hy + 4]))
                    for a in cfg["anchors"]:
                        if small and not a.get("mobile"):
                            continue
                        m = by_name[a["name"]]
                        x = W / 2 + m["a"] * unit * math.cos(math.radians(m["i"]))
                        y = cy - m["a"] * unit * math.sin(math.radians(m["i"]))
                        ox, oy = a["ox"], a["oy"]
                        side = 1 if ox >= 0 else -1
                        tx, ty = x + ox + side * 5, y + oy + fs * 0.33
                        label = a.get("label", a["name"])
                        tw = (fs + 1) * len(label) * 0.56
                        box = [tx, ty - fs, tx + tw, ty + 4] if side > 0 else [tx - tw, ty - fs, tx, ty + 4]
                        self.assertTrue(
                            4 <= box[0] and box[2] <= W - 4 and 4 <= box[1] and box[3] <= H - 4,
                            f"{html_path.name} small={small} label out of bounds: {label} {box}",
                        )
                        boxes.append((label, box))
                    for i in range(len(boxes)):
                        n1, b1 = boxes[i]
                        for j in range(i + 1, len(boxes)):
                            n2, b2 = boxes[j]
                            overlaps = b1[0] < b2[2] and b1[2] > b2[0] and b1[1] < b2[3] and b1[3] > b2[1]
                            self.assertFalse(overlaps, f"{html_path.name} small={small} overlap: {n1} vs {n2}")

    def test_outer_extra_moons_json_and_sources(self):
        path = REPO / "data/orbits/outer_extra_moons.json"
        self.assertTrue(path.is_file())
        data = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(data["integration"]["saturn"]["span_years"], 1_000)
        self.assertEqual(data["integration"]["uranus"]["span_years"], 100_000)
        self.assertEqual(data["neptune"], [])
        self.assertEqual(data["epoch_jdtdb"], 2460676.5)
        self.assertEqual(len(data["saturn"]), 8)
        self.assertEqual(len(data["uranus"]), 4)
        sources_md = (REPO / "SOURCES.md").read_text(encoding="utf-8")
        for planet in ("saturn", "uranus"):
            for m in data[planet]:
                self.assertIn(m["name"], sources_md)
                self.assertTrue(math.isfinite(m["H_V"]) and m["diameter_km"] > 0)
                self.assertTrue(all(ln["url"].startswith("https://") for ln in m["links"]))
                mean = m["mean"]
                self.assertTrue(mean["bound"])
                for k in ("a_mean_mkm", "e_mean", "i_ecl_mean_deg", "i_porb_mean_deg", "P_mean_days"):
                    self.assertTrue(math.isfinite(mean[k]))

    def test_future_neptune_candidate(self):
        from pipelines import build_saturn_uranus_polar as atlas

        data = json.loads(atlas.OUTER_EXTRAS.read_text(encoding="utf-8"))
        template = data["uranus"][0]
        data["neptune"] = [dict(template, name="test-only", group="Sao")]
        data["integration"]["neptune"] = data["integration"]["uranus"].copy()
        payload, _ = atlas.build_neptune([], {}, {}, {}, data)
        self.assertEqual(payload["extra"][0]["n"], "test-only")
        self.assertTrue(atlas.candidate_badge(payload).endswith("+1 public candidate"))
        self.assertIn("100,000-yr", atlas.candidate_subtitle(payload, data, "neptune"))
        with tempfile.TemporaryDirectory() as tmp:
            from unittest.mock import patch
            empty = dict(known=[], extra=[])
            with patch.object(atlas, "REPO", Path(tmp)):
                atlas.export_outer_irregular_catalog(empty, empty, payload, data)
            catalog = json.loads((Path(tmp) / "catalog/outer_irregular_moons.json").read_text())
            self.assertEqual(catalog["moons"][0]["element_type"], "nbody_100000yr_mean")
            self.assertEqual(catalog["counts"]["by_planet"]["Neptune"]["extra_public"], 1)
        data["neptune"][0]["mean"]["n_samples"] = 3000
        with self.assertRaisesRegex(ValueError, "incomplete"):
            atlas.ice_giant_candidates(data, "neptune")

    @unittest.skipUnless(importlib.util.find_spec("rebound"), "optional REBOUND integrator")
    def test_ice_giant_epoch_roundtrip(self):
        from pipelines import integrate_ice_giants as ice

        system = json.loads(ice.SYSTEM.read_text())
        moon = json.loads(ice.ORBITS.read_text())["uranus"][0]
        orbit = moon["epoch_2025"]
        for planet in ("uranus", "neptune"):
            ice.integrate(system, planet, [moon], years=1, samples_per_year=1)
            mean = moon["mean"]
            self.assertAlmostEqual(mean["a_mean_mkm"], orbit["a_mkm"], places=8)
            self.assertAlmostEqual(mean["e_mean"], orbit["e"], places=8)
            self.assertAlmostEqual(mean["i_ecl_mean_deg"], orbit["i_deg"], places=8)
            if planet == "uranus":
                self.assertAlmostEqual(mean["P_mean_days"], orbit["P_days"], places=7)
            else:
                self.assertLess(mean["P_mean_days"], orbit["P_days"])

    def test_launcher_and_jupiter_crosslinks(self):
        idx = (REPO / "viz/index.html").read_text(encoding="utf-8")
        for target in (
            "jupiter_jmrd_3d_orbits.html",
            "saturn_moons_polar.html",
            "uranus_moons_polar.html",
            "neptune_moons_polar.html",
        ):
            self.assertIn(target, idx)
        jup = (REPO / "viz/jupiter_jmrd_3d_orbits.html").read_text(encoding="utf-8")
        for target in (
            "saturn_moons_polar.html",
            "uranus_moons_polar.html",
            "neptune_moons_polar.html",
            "SOURCES.md",
            'id="btnTheme"',
            ":root.light",
            "selected: null,",
            "Other designations",
        ):
            self.assertIn(target, jup)
        self.assertNotIn("Also designated", jup)
        self.assertNotIn("Mkm", jup)
        self.assertNotIn('MOONS.find(m => m.n === "JMRD263")', jup)
        jup_raw = json.loads(jup.split("const RAW = ")[1].split(";\n", 1)[0])
        jup_by = {m["n"]: m for m in jup_raw["known"] + jup_raw["jmrd"] + jup_raw["extra"]}
        self.assertIn("Jupiter LXIX", jup_by["S/2017 J 8"]["alias"])
        self.assertIn("Jupiter LIII", jup_by["Dia"]["alias"])
        self.assertIn("S/2000 J 11", jup_by["Dia"]["alias"])
        self.assertIn("j1c041a", jup_by["JMRD263"].get("desig", "") or jup_by["JMRD263"].get("alias", ""))
        for p in (REPO / "viz/jupiter_jmrd_3d_orbits.html", SAT_HTML, URA_HTML, NEP_HTML):
            ptxt = p.read_text(encoding="utf-8")
            self.assertIn("Mean · Laplace / Ecliptic", ptxt, p.name)
            self.assertIn("Mean · True ecliptic", ptxt, p.name)
            self.assertNotIn("Equatorial / Ecliptic", ptxt, p.name)
        for p in (SAT_HTML, URA_HTML, NEP_HTML):
            ptxt = p.read_text(encoding="utf-8")
            self.assertIn('`Diameter ${m.measured ? "" : "≈ "}${diameter} km`', ptxt)
            self.assertNotIn("Radius ${", ptxt)
            for label in (
                " / oppositions",
                "Observational arc",
                "Date span",
                "Obs / 2D RMS",
                "no local fit",
                "Est. abs. mag H<sub>V</sub>",
                "Other designations",
            ):
                self.assertIn(label, ptxt)
            self.assertNotIn("Mean frame", ptxt)
            self.assertNotIn("Also designated", ptxt)
        # Verify <= 1 anchor per family and enriched designations on SUN
        sat_cfg, sat_raw, _ = extract_payload(SAT_HTML)
        ura_cfg, ura_raw, _ = extract_payload(URA_HTML)
        nep_cfg, nep_raw, _ = extract_payload(NEP_HTML)
        for cfg, raw in ((sat_cfg, sat_raw), (ura_cfg, ura_raw), (nep_cfg, nep_raw)):
            by_name = {m["n"]: m for m in raw["known"] + raw["extra"]}
            anchor_groups = [by_name[a["name"]]["g"] for a in cfg["anchors"]]
            self.assertEqual(len(anchor_groups), len(set(anchor_groups)), f"Multiple anchors in same family for {cfg['slug']}")
            for m in raw["known"]:
                self.assertRegex(m["ep"], r"^\d{4}-\d{2}-\d{2}$", f"{m['n']} bad ep={m['ep']}")
                if m["g"] in ("Major", "Inner"):
                    self.assertNotIn("nobs", m, m["n"])
                elif m.get("fit"):
                    self.assertIn(cfg["slug"], ("saturn", "uranus"))
                    if cfg["slug"] == "uranus":
                        self.assertEqual(m["n"], "S/2023 U 1")
                        self.assertEqual((m["g"], m["opp"], m["nobs"]), ("Caliban", 5, 20))
                        self.assertGreater(m["arc"], 6200, m["n"])
                        self.assertEqual(m["span"], "2008-09-01 to 2025-10-23")
                        self.assertTrue(math.isfinite(m["rms"]) and m["rms"] < 0.5, m["n"])
                        self.assertIn("https://skydex.org/s2023-u1-subaru-2008", [ln["url"] for ln in m["links"]])
                        continue
                    sat_itf = {"S/2023 S 48", "S/2019 S 32", "S/2023 S 7", "S/2023 S 22", "S/2023 S 23"}
                    sat_cfht = {"S/2023 S 16", "S/2023 S 18", "S/2023 S 32", "S/2023 S 34", "S/2023 S 45", "S/2023 S 46"}
                    self.assertIn(m["n"], sat_itf | sat_cfht)
                    if m["n"] in sat_itf:
                        self.assertGreaterEqual(m["opp"], 3, m["n"])
                        self.assertGreater(m["arc"], 6400, m["n"])
                        self.assertTrue(m["span"].startswith(("2004-12-12", "2006-02-01")), m["n"])
                        self.assertTrue(math.isfinite(m["rms"]) and m["rms"] < 0.7, m["n"])
                    else:
                        self.assertGreaterEqual(m["opp"], 2, m["n"])
                        self.assertGreater(m["arc"], 1100, m["n"])
                        self.assertTrue(m["span"].startswith(("2019-07-03", "2019-07-04", "2020-06-24", "2020-07-24")), m["n"])
                        self.assertTrue(math.isfinite(m["rms"]) and m["rms"] < 0.35, m["n"])
                        if m["n"] == "S/2023 S 18":
                            self.assertEqual(m["g"], "Gallic")
                    if m["n"] == "S/2023 S 7":
                        self.assertEqual((m["g"], m["sg"], m["opp"]), ("Inuit", "Kiviuq", 5))
                        self.assertIn("https://skydex.org/s-2023-s-7-s-22-2004-2020-sightings", [ln["url"] for ln in m["links"]])
                    elif m["n"] == "S/2023 S 22":
                        self.assertEqual((m["g"], m["sg"], m["opp"]), ("Inuit", "Siarnaq", 3))
                        self.assertIn("https://skydex.org/s-2023-s-7-s-22-2004-2020-sightings", [ln["url"] for ln in m["links"]])
                    elif m["n"] == "S/2023 S 23":
                        self.assertEqual((m["g"], m["sg"], m["opp"]), ("Norse", "Mundilfari", 3))
                        self.assertIn("https://skydex.org/jupiter-saturn-itf-2003-2026#followup-s2023-s23-subaru-cfht", [ln["url"] for ln in m["links"]])
                else:
                    self.assertGreater(m["nobs"], 0, m["n"])
                    self.assertGreaterEqual(m["opp"], 1, m["n"])
                    self.assertGreaterEqual(m["arc"], 0, m["n"])
                    self.assertIn(" to ", m["span"], m["n"])
                    self.assertIsNone(m["rms"], m["n"])
        self.assertIn("Saturn IX", {m["n"]: m for m in sat_raw["known"]}["Phoebe"]["alias"])
        ura_by = {m["n"]: m for m in ura_raw["known"] + ura_raw["extra"]}
        self.assertIn("Uranus XVI", ura_by["Caliban"]["alias"])
        self.assertIn("S/1997 U 1", ura_by["Caliban"]["alias"])
        self.assertIn("Uranus XXVIII", ura_by["S/2025 U 1"]["alias"])
        self.assertEqual(ura_by["u24108b"]["alias"], "D101")
        self.assertIn("Neptune I", {m["n"]: m for m in nep_raw["known"]}["Triton"]["alias"])

    def test_outer_irregular_catalog_files(self):
        import csv
        from collections import Counter

        cat = REPO / "catalog"
        csv_path = cat / "outer_irregular_moons.csv"
        json_path = cat / "outer_irregular_moons.json"
        md_path = cat / "OUTER_IRREGULAR_MOONS.md"
        for p in (csv_path, json_path, md_path):
            self.assertTrue(p.is_file(), f"Missing {p}")

        data = json.loads(json_path.read_text(encoding="utf-8"))
        moons = data["moons"]
        self.assertEqual(data["counts"]["total"], 298)
        self.assertEqual(len(moons), 298)
        self.assertEqual(data["counts"]["published"], 286)
        self.assertEqual(data["counts"]["extra_public"], 12)
        self.assertEqual(data["extra_mean_span_years_by_planet"], {"Saturn": 1000, "Uranus": 100000})
        by_p = Counter((m["planet"], m["source"]) for m in moons)
        self.assertEqual(by_p[("Saturn", "published")], 268)
        self.assertEqual(by_p[("Saturn", "extra_public")], 8)
        self.assertEqual(by_p[("Uranus", "published")], 10)
        self.assertEqual(by_p[("Uranus", "extra_public")], 4)
        self.assertEqual(by_p[("Neptune", "published")], 8)
        self.assertEqual(by_p[("Neptune", "extra_public")], 0)

        with csv_path.open(newline="", encoding="utf-8") as f:
            csv_rows = list(csv.DictReader(f))
        self.assertEqual(len(csv_rows), 298)

        for m, cr in zip(moons, csv_rows, strict=True):
            self.assertNotIn(m["group"], ("Major", "Inner"))
            self.assertEqual(m["element_type"], cr["element_type"])
            self.assertEqual((m["planet"], m["name"], m["source"], m["group"]),
                             (cr["planet"], cr["name"], cr["source"], cr["group"]))
            self.assertTrue(math.isfinite(m["a_mkm"]) and m["a_mkm"] > 0)
            self.assertTrue(math.isfinite(m["e"]) and 0 <= m["e"] < 1.0)
            self.assertTrue(math.isfinite(m["i_ecl_deg"]) and 0 <= m["i_ecl_deg"] <= 180.0)
            self.assertTrue(math.isfinite(m["i_porb_deg"]) and 0 <= m["i_porb_deg"] <= 180.0)
            self.assertTrue(math.isfinite(m["diameter_km"]) and m["diameter_km"] > 0)
            self.assertAlmostEqual(float(cr["a_mkm"]), m["a_mkm"], places=5)
            self.assertAlmostEqual(float(cr["e"]), m["e"], places=4)
            self.assertAlmostEqual(float(cr["i_ecl_deg"]), m["i_ecl_deg"], places=2)
            self.assertEqual(cr["diameter_km"], f"{m['diameter_km']:.2f}")
            self.assertNotIn("radius_km", m)
            self.assertNotIn("radius_km", cr)

        extras = json.loads((REPO / "data/orbits/outer_extra_moons.json").read_text(encoding="utf-8"))
        ext_in_cat = {(m["planet"], m["name"]): m for m in moons if m["source"] == "extra_public"}
        for pk in ("saturn", "uranus"):
            for ex in extras[pk]:
                cm = ext_in_cat[(pk.title(), ex["name"])]
                years = extras["integration"][pk]["span_years"]
                self.assertEqual(cm["element_type"], f"nbody_{years}yr_mean")
                if pk == "uranus":
                    self.assertEqual(ex["mean"]["n_samples"], 300_000)
                self.assertEqual(cm["e"], round(ex["mean"]["e_mean"], 4))
                self.assertEqual(cm["i_porb_deg"], round(ex["mean"]["i_porb_mean_deg"], 2))
                self.assertAlmostEqual(cm["a_mkm"], ex["mean"]["a_mean_mkm"], places=3)
                self.assertEqual(cm["n_obs"], ex["n_obs"])
                self.assertEqual(cm["n_opp"], ex["n_opp"])
                self.assertIn(ex["name"], md_path.read_text(encoding="utf-8"))

    def test_jupiter_extra_links_and_outer_astrometry(self):
        from jovian_moons.mpc import parse_mpc80_file

        jup = (REPO / "viz/jupiter_jmrd_3d_orbits.html").read_text(encoding="utf-8")
        self.assertIn(".insp-link", jup)
        self.assertIn("m.links && m.links.length", jup)
        jup_raw = json.loads(jup.split("const RAW = ")[1].split(";\n", 1)[0])
        local_only = {"S229424", "j4c0371", "j1c0071", "jw14948"}
        catalog = json.loads((REPO / "catalog/multi_opp_moons_catalog.json").read_text(encoding="utf-8"))
        reports = {m["name"]: m.get("external_updates", []) for m in catalog["moons"]
                   if m["source"].startswith("extra_unpublished")}
        self.assertCountEqual((m["n"] for m in jup_raw["extra"]), reports.keys())
        for m in jup_raw["extra"]:
            updates = reports[m["n"]]
            if m["n"] in local_only and not updates:
                self.assertNotIn("links", m, m["n"])
                self.assertIn("See SOURCES.md.", m.get("note", ""), m["n"])
            else:
                self.assertTrue(m.get("links"), f"Missing links for {m['n']}")
                self.assertTrue(all(ln["url"].startswith("https://") for ln in m["links"]), m["n"])
                self.assertNotIn("See SOURCES.md", m.get("note", ""), m["n"])
                self.assertLessEqual({r["url"] for r in updates}, {ln["url"] for ln in m["links"]}, m["n"])

        # Outer extra candidate Skydex links
        _, sat_raw, _ = extract_payload(SAT_HTML)
        sat_by = {m["n"]: m for m in sat_raw["extra"]}
        for nm in ("S5606a", "w525905"):
            urls = {ln["url"] for ln in sat_by[nm]["links"]}
            self.assertIn("https://skydex.org/jupiter-saturn-itf-2003-2026", urls)
            self.assertTrue(any("sso.fullnode.pro/n-sats/" in u for u in urls))

        _, ura_raw, _ = extract_payload(URA_HTML)
        for m in ura_raw["extra"]:
            urls = {ln["url"] for ln in m["links"]}
            self.assertIn("https://skydex.org/uranus-subaru-2008-2024", urls)
            self.assertIn("https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8", urls)

        # Raw 80-column MPC astrometry file for Saturn (3) + Uranus (4) extra candidates
        astro = REPO / "data/astrometry/outer_extra_moons.mpc"
        self.assertTrue(astro.is_file(), f"Missing {astro}")
        for i, ln in enumerate(astro.read_text(encoding="utf-8").splitlines(), 1):
            if ln:
                self.assertEqual(len(ln), 80, f"Line {i} len={len(ln)}")
        parsed = parse_mpc80_file(astro)
        expected_counts = {
            "S8632a": 24,
            "S5606a": 23,
            "w525905": 13,
            "Sr385319": 17,
            "Sa325214": 14,
            "Sn015721": 9,
            "Sk335617": 16,
            "k065418": 14,
            "u24108b": 10,
            "u24112b": 14,
            "u24112c": 13,
            "u24116a": 18,
        }
        self.assertEqual({k: len(v) for k, v in parsed.items()}, expected_counts)
        self.assertEqual(sum(len(v) for v in parsed.values()), 185)

        # Clean Saturn published-moon ITF extension astrometry (no 2007-01-16 zigzag lines)
        ext_sat = REPO / "data/astrometry/saturn_published_extensions.mpc"
        self.assertTrue(ext_sat.is_file(), f"Missing {ext_sat}")
        for i, ln in enumerate(ext_sat.read_text(encoding="utf-8").splitlines(), 1):
            if ln:
                self.assertEqual(len(ln), 80, f"Line {i} len={len(ln)}")
                if ln[:12].strip() == "SK19S320":
                    self.assertNotIn("2007 01 16", ln)
        parsed_sat = parse_mpc80_file(ext_sat)
        self.assertEqual(
            {k: len(v) for k, v in parsed_sat.items()},
            {
                "SK23S480": 18, "SK19S320": 28, "SK23S070": 22, "SK23S220": 17, "SK23S230": 17,
                "SK23S160": 17, "SK23S180": 20, "SK23S320": 16, "SK23S340": 16, "SK23S450": 16, "SK23S460": 16,
            },
        )
        self.assertEqual(sum(len(v) for v in parsed_sat.values()), 203)

        # Confirm all refits appear properly in catalog/outer_irregular_moons.{json,csv}
        cat_json = json.loads((REPO / "catalog/outer_irregular_moons.json").read_text(encoding="utf-8"))
        extras_json = json.loads((REPO / "data/orbits/outer_extra_moons.json").read_text(encoding="utf-8"))
        refits_by_name = {r["name"]: r for r in extras_json["saturn_refits"]}
        cat_by = {(m["planet"], m["name"]): m for m in cat_json["moons"]}
        self.assertEqual(cat_by[("Saturn", "Phoebe")]["H_V"], 6.89)
        self.assertEqual(cat_by[("Neptune", "Nereid")]["H_V"], 4.0)
        for nm, exp_nobs, exp_nopp in (
            ("S/2023 S 48", 18, 4),
            ("S/2019 S 32", 28, 4),
            ("S/2023 S 7", 22, 5),
            ("S/2023 S 22", 17, 3),
            ("S/2023 S 23", 17, 3),
            ("S/2023 S 16", 17, 4),
            ("S/2023 S 18", 20, 4),
            ("S/2023 S 32", 16, 3),
            ("S/2023 S 34", 16, 3),
            ("S/2023 S 45", 16, 3),
            ("S/2023 S 46", 16, 2),
        ):
            cm = cat_by[("Saturn", nm)]
            rf = refits_by_name[nm]
            self.assertEqual(cm["source"], "published")
            self.assertEqual(cm["element_type"], "nbody_1000yr_mean")
            self.assertEqual(cm["n_opp"], exp_nopp)
            self.assertEqual(cm["n_obs"], exp_nobs)
            self.assertAlmostEqual(cm["rms_2d_arcsec"], rf["rms_2d_arcsec"], places=4)
            self.assertAlmostEqual(cm["a_mkm"], rf["mean"]["a_mean_mkm"], places=3)

        ext_ura = REPO / "data/astrometry/uranus_published_extensions.mpc"
        self.assertTrue(ext_ura.is_file(), f"Missing {ext_ura}")
        for i, ln in enumerate(ext_ura.read_text(encoding="utf-8").splitlines(), 1):
            if ln:
                self.assertEqual(len(ln), 80, f"Line {i} len={len(ln)}")
        parsed_ura = parse_mpc80_file(ext_ura)
        self.assertEqual({k: len(v) for k, v in parsed_ura.items()}, {"SK23U010": 20})
        u1_cm = cat_by[("Uranus", "S/2023 U 1")]
        u1_rf = next(r for r in extras_json["uranus_refits"] if r["name"] == "S/2023 U 1")
        self.assertEqual(u1_cm["source"], "published")
        self.assertEqual(u1_cm["element_type"], "nbody_100000yr_mean")
        self.assertEqual(u1_cm["n_opp"], 5)
        self.assertEqual(u1_cm["n_obs"], 20)
        self.assertAlmostEqual(u1_cm["rms_2d_arcsec"], u1_rf["rms_2d_arcsec"], places=4)
        self.assertAlmostEqual(u1_cm["a_mkm"], u1_rf["mean"]["a_mean_mkm"], places=3)


if __name__ == "__main__":
    unittest.main()
