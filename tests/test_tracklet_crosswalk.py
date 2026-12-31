"""Tests for catalog/tracklet_crosswalk.csv and catalog/TRACKLET_CROSSWALK.md."""
import csv
import json
import re
import unittest
from collections import Counter
from pathlib import Path

from pipelines import build_tracklet_crosswalk as cw

REPO = Path(__file__).resolve().parent.parent
CSV_PATH = REPO / "catalog/tracklet_crosswalk.csv"
MD_PATH = REPO / "catalog/TRACKLET_CROSSWALK.md"


class TrackletCrosswalkTest(unittest.TestCase):
    def test_files_exist_and_match_builder(self):
        self.assertTrue(CSV_PATH.is_file(), "Missing catalog/tracklet_crosswalk.csv")
        self.assertTrue(MD_PATH.is_file(), "Missing catalog/TRACKLET_CROSSWALK.md")

        moons, expected_rows = cw.build_crosswalk_data()
        expected_md = cw.render_markdown(moons, expected_rows)

        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            actual_rows = list(csv.DictReader(f))
        self.assertEqual(actual_rows, expected_rows)
        self.assertEqual(MD_PATH.read_text(encoding="utf-8"), expected_md)

    def test_counts_and_uniqueness(self):
        moons, rows = cw.build_crosswalk_data()
        by_planet = Counter(m["planet"] for m in moons)
        self.assertEqual(len(moons), 109)
        self.assertEqual(by_planet["Jupiter"], 85)
        self.assertEqual(by_planet["Saturn"], 19)
        self.assertEqual(by_planet["Uranus"], 5)

        by_j_cat = Counter(m["category"] for m in moons if m["planet"] == "Jupiter")
        self.assertEqual(by_j_cat["jmrd"], 24)
        self.assertEqual(by_j_cat["jmrd_single_opp"], 3)
        self.assertEqual(by_j_cat["project_linkage"], 4)
        self.assertEqual(by_j_cat["external_public"], 21)
        self.assertEqual(by_j_cat["published_extended"], 28)
        self.assertEqual(by_j_cat["published"], 5)

        # Every tracklet_id maps uniquely to a single (planet, moon_name)
        seen = {}
        for r in rows:
            owner = (r["planet"], r["moon_name"])
            if r["tracklet_id"] in seen:
                self.fail(f"Duplicate tracklet_id {r['tracklet_id']}: {seen[r['tracklet_id']]} vs {owner}")
            seen[r["tracklet_id"]] = owner

    def test_covers_all_catalog_and_outer_aliases(self):
        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        owner_map = {(r["planet"], r["tracklet_id"]): r["moon_name"] for r in rows}
        packed_re = re.compile(r"^(?:SK\d{2}[JSU]\d{2}[0-9A-Z]|J\d{3}S)$")

        with (REPO / "catalog/multi_opp_moons_catalog.csv").open(newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                for tok in r["aliases"].split(";"):
                    t = tok.strip().split("@", 1)[0].strip()
                    if not t or packed_re.match(t):
                        continue
                    self.assertEqual(
                        owner_map.get(("Jupiter", t)),
                        r["name"],
                        f"Missing/mismatched Jupiter alias {t} -> {r['name']}",
                    )

        outer = json.loads((REPO / "data/orbits/outer_extra_moons.json").read_text(encoding="utf-8"))
        for pk in ("saturn", "uranus"):
            planet = pk.title()
            for c in outer[pk]:
                self.assertEqual(owner_map.get((planet, c["name"])), c["name"])
                for al in c.get("aliases") or []:
                    self.assertEqual(owner_map.get((planet, al)), c["name"])
            for rf in outer.get(f"{pk}_refits", []):
                for trk in rf.get("itf_tracklets") or []:
                    self.assertEqual(owner_map.get((planet, trk)), rf["name"])

    def test_spot_checks(self):
        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            by_tid = {r["tracklet_id"]: r for r in csv.DictReader(f)}

        checks = [
            ("J1wc1", "Jupiter", "JMRD227", "itf_tracklet"),
            ("JMRD205", "Jupiter", "JMRD227", "jmrd_alias"),
            ("JMRD213", "Jupiter", "S/2011 J 4", "jmrd_alias"),
            ("JMRD221", "Jupiter", "S/2021 J 7", "jmrd_alias"),
            ("JMRD224", "Jupiter", "S/2021 J 7", "jmrd_alias"),
            ("JMRD265", "Jupiter", "S/2021 J 8", "jmrd_alias"),
            ("J1wc5", "Jupiter", "S/2021 J 8", "itf_tracklet"),
            ("j8t0917", "Jupiter", "S/2021 J 8", "archival_tag"),
            ("j5w8417", "Jupiter", "S/2010 J 5", "archival_tag"),
            ("j5w8418", "Jupiter", "S/2010 J 5", "archival_tag"),
            ("j1c026a", "Jupiter", "S/2010 J 5", "itf_tracklet"),
            ("MLJ01", "Jupiter", "as09c2b", "public_id"),
            ("as09c2b", "Jupiter", "as09c2b", "itf_tracklet"),
            ("JUL0005", "Jupiter", "j4c103b", "public_id"),
            ("j4c103b", "Jupiter", "j4c103b", "itf_tracklet"),
            ("jw8120c", "Jupiter", "jw8120c", "itf_tracklet"),
            ("JMRDS12", "Jupiter", "S229424", "itf_tracklet"),
            ("j1c142b", "Jupiter", "S229424", "itf_tracklet"),
            ("j3131c5", "Jupiter", "S229424", "itf_tracklet"),
            ("K705511", "Jupiter", "Dia", "itf_tracklet"),
            ("S-1567BD", "Saturn", "S5606a", "public_id"),
            ("S5606a", "Saturn", "S5606a", "itf_tracklet"),
            ("T09655", "Saturn", "S/2019 S 32", "itf_tracklet"),
            ("D101", "Uranus", "u24108b", "public_id"),
            ("u24108b", "Uranus", "u24108b", "itf_tracklet"),
            ("ura23c5", "Uranus", "S/2023 U 1", "itf_tracklet"),
        ]
        for tid, planet, moon, id_type in checks:
            self.assertIn(tid, by_tid, tid)
            row = by_tid[tid]
            self.assertEqual((row["planet"], row["moon_name"], row["id_type"]), (planet, moon, id_type), tid)
        self.assertEqual(by_tid["J1wc5"]["note"], "")


if __name__ == "__main__":
    unittest.main()
