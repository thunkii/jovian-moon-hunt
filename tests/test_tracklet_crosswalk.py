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
        catalog = json.loads((REPO / "catalog/multi_opp_moons_catalog.json").read_text())
        extras = {m["name"]: m for m in catalog["moons"] if m["source"].startswith("extra_unpublished")}
        self.assertGreaterEqual(len(extras), 66)
        self.assertEqual(len(moons), 98 + len(extras))
        self.assertEqual(by_planet["Jupiter"], 74 + len(extras))
        self.assertEqual(by_planet["Saturn"], 19)
        self.assertEqual(by_planet["Uranus"], 5)

        by_j_cat = Counter(m["category"] for m in moons if m["planet"] == "Jupiter")
        self.assertEqual(by_j_cat["jmrd"], 34)
        self.assertEqual(by_j_cat["jmrd_single_opp"], 3)
        self.assertEqual(by_j_cat["project_linkage"], 4)
        self.assertEqual(by_j_cat["external_public"], len(extras) - 4)
        self.assertEqual(by_j_cat["published_extended"], 28)
        self.assertEqual(by_j_cat["published"], 9)

        candidates = [m for m in moons if m["planet"] == "Jupiter" and
                      m["category"] in ("project_linkage", "external_public")]
        self.assertCountEqual((m["moon_name"] for m in candidates), extras.keys())
        for m in candidates:
            source = extras[m["moon_name"]]
            self.assertIn(source["name"], m["tokens"])
            self.assertEqual((int(m["n_obs"]), int(m["n_opp"])), (source["n_obs"], source["n_opp"]))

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
        subaru_re = re.compile(r"^S0[23]B\d{3}$")

        # Subaru blind-search IDs are omitted from the crosswalk entirely
        for r in rows:
            self.assertNotRegex(r["tracklet_id"], subaru_re)

        with (REPO / "catalog/multi_opp_moons_catalog.csv").open(newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                for tok in r["aliases"].split(";"):
                    t = tok.strip().split("@", 1)[0].strip()
                    if not t or packed_re.match(t):
                        continue
                    if subaru_re.match(t):
                        self.assertNotIn(("Jupiter", t), owner_map)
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

    def test_skydex_public_ids_and_joint_fits(self):
        moons, rows = cw.build_crosswalk_data()
        # Only the original two reports have these specific joint-fit totals.
        catalog = json.loads((REPO / "catalog/multi_opp_moons_catalog.json").read_text())
        new_ids = {alias for m in catalog["moons"] for report in m.get("external_updates", [])
                   for alias in report["new_aliases"]}
        emv = [r for r in rows if re.fullmatch(r"EMv\d+", r["tracklet_id"])]
        self.assertTrue(all(r["id_type"] == "public_id" for r in emv))
        owners = {r["tracklet_id"]: r["moon_name"] for r in emv if r["tracklet_id"] not in new_ids}
        self.assertEqual(len(owners), 53)
        self.assertFalse(any(n.startswith("EMv") for n in owners.values()))
        recovered = {
            "EMv11": "jw8120c", "EMv15": "J4c8", "EMv37": "JMRD302",
            "EMv38": "JMRD203", "EMv39": "JMRD251", "EMv40": "JMRD303",
            "EMv41": "JMRD201", "EMv47": "JMRDS49", "EMv60": "JMRD214",
            "EMv61": "JMRD231", "EMv64": "JMRD304", "EMv67": "JMRD243",
        }
        for alias, name in recovered.items():
            self.assertEqual(owners[alias], name)
        candidates = set(owners.values()) - set(recovered.values())
        self.assertEqual(len(candidates), 41)
        tracks = {r["tracklet_id"]: r for r in rows
                  if r["moon_name"] in candidates and r["id_type"] == "itf_tracklet"
                  and r["tracklet_id"] not in new_ids}
        self.assertEqual(len(tracks), 62)
        for name in candidates:
            self.assertEqual(tracks[name]["moon_name"], name)
        # Fit provenance belongs in the catalog, not in crosswalk labels.
        self.assertFalse(any(re.search(r"\+\d+ fitted", r["note"]) for r in rows))
        extensions = {m["name"]: m["ext_sources"] for m in catalog["moons"]}

        def fitted(names):
            return sum(int(tag.split("(+")[1][:-1]) for name in names for tag in extensions[name])

        self.assertEqual(fitted(candidates), 230)
        self.assertIn("2021-09-05 only", tracks["jcc8sep"]["note"])
        self.assertIn("2022-10-15 only", tracks["K1047c8"]["note"])
        for alias, name in {"EMv10": "S1011322", "EMv30": "S2911225", "EMv57": "S2711826",
                            "EMv45": "JMRDS27", "EMv53": "JMRDS07", "EMv17": "jcc8sep",
                            "EMv36": "118a12", "EMv14": "j2067c4", "EMv25": "j4c124b"}.items():
            self.assertEqual(owners[alias], name)
        self.assertEqual(tracks["j3c036c"]["moon_name"], "S1011322")
        self.assertNotIn("jw14908", tracks)

        included = {tag.split("(+")[0] for name in recovered.values() for tag in extensions[name]}
        repeats = {
            r["tracklet_id"] for r in rows
            if r["moon_name"] in recovered.values() and r["note"] == "T09 reductions used instead"
        }
        self.assertEqual(repeats, {"S85180", "S85279b"})
        recovery_ids = {r["tracklet_id"]: r["moon_name"] for r in rows
                        if r["id_type"] == "itf_tracklet" and r["tracklet_id"] in included | repeats}
        self.assertEqual(fitted(recovered.values()), 54)
        self.assertEqual(recovery_ids, {
            "J4c8": "J4c8", "K705508": "JMRD302", "j1c010a": "JMRD203",
            "j3c130a": "JMRD251", "as09c6c": "JMRD251", "S85180": "JMRD251",
            "j1c040a": "JMRD303", "j4c1101": "JMRDS49", "S2011225": "JMRDS49",
            "j1133c8": "JMRD214", "S3511526": "JMRD214", "j1c137c": "JMRD231",
            "JMRDS10": "JMRD231", "j4c016a": "JMRD304", "j4c114a": "JMRD243",
            "S85279b": "JMRD243",
        })

        # Public aliases must also appear on the correct row of the human-readable table.
        md_rows = {
            line.split("`")[1]: line for line in cw.render_markdown(moons, rows).splitlines()
            if line.startswith("| `")
        }
        for alias, primary in owners.items():
            self.assertIn(f"`{alias}`", md_rows[primary])

    def test_spot_checks(self):
        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            by_tid = {r["tracklet_id"]: r for r in csv.DictReader(f)}

        checks = [
            ("J1wc1", "Jupiter", "JMRD227", "itf_tracklet"),
            ("JMRD205", "Jupiter", "JMRD227", "jmrd_alias"),
            ("JMRD206", "Jupiter", "JMRD251", "jmrd_alias"),
            ("JMRD216", "Jupiter", "JMRD304", "jmrd_alias"),
            ("JMRDS49", "Jupiter", "JMRDS49", "itf_tracklet"),
            ("JMRDS07", "Jupiter", "JMRDS07", "itf_tracklet"),
            # Non-S85 JMRD aliases
            ("JMRDS40", "Jupiter", "JMRD236", "itf_tracklet"),
            ("j2c1181", "Jupiter", "JMRD238", "itf_tracklet"),
            ("j2049c4", "Jupiter", "JMRD212", "itf_tracklet"),
            ("SJc0046", "Jupiter", "JMRD252", "itf_tracklet"),
            # Sheppard 2003 S85* JMRD tracklets (T09 reductions used instead)
            ("S85174", "Jupiter", "JMRD223", "itf_tracklet"),
            ("S85175", "Jupiter", "JMRD226", "itf_tracklet"),
            ("S85175b", "Jupiter", "JMRD227", "itf_tracklet"),
            ("S85202b", "Jupiter", "JMRD236", "itf_tracklet"),
            ("S85207b", "Jupiter", "JMRD237", "itf_tracklet"),
            ("S85279c", "Jupiter", "JMRD242", "itf_tracklet"),
            ("S85287", "Jupiter", "JMRD256", "itf_tracklet"),
            ("S85294", "Jupiter", "JMRD258", "itf_tracklet"),
            # Extended published Jupiter moons
            ("j1149c8", "Jupiter", "S/2017 J 13", "itf_tracklet"),
            ("j1142c2", "Jupiter", "S/2017 J 17", "itf_tracklet"),
            ("109a30", "Jupiter", "S/2017 J 9", "itf_tracklet"),
            ("je15246", "Jupiter", "S/2003 J 4", "itf_tracklet"),
            ("C3wV1MT", "Jupiter", "Dia", "itf_tracklet"),
            ("C3zc1Lc", "Jupiter", "Dia", "itf_tracklet"),
            ("A0sW1Ms", "Jupiter", "Eirene", "itf_tracklet"),
            ("C3zc1Oe", "Jupiter", "Eirene", "itf_tracklet"),
            ("C3za1L4", "Jupiter", "Eupheme", "itf_tracklet"),
            ("C3za1Iw", "Jupiter", "S/2011 J 1", "itf_tracklet"),
            # Unextended published Jupiter moons from local ITF
            ("C3zc1Kh", "Jupiter", "S/2017 J 6", "itf_tracklet"),
            ("jw14908", "Jupiter", "S/2018 J 5", "itf_tracklet"),
            ("C3za1M0", "Jupiter", "S/2010 J 1", "itf_tracklet"),
            ("C3za1M2", "Jupiter", "Philophrosyne", "itf_tracklet"),
            ("C3za1Oa", "Jupiter", "Ersa", "itf_tracklet"),
            ("C3zc1KN", "Jupiter", "S/2003 J 16", "itf_tracklet"),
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
            ("JUL0005", "Jupiter", "J4c8", "public_id"),
            ("j4c103b", "Jupiter", "J4c8", "itf_tracklet"),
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
        for excluded in ("S02B003", "S03B005", "S03B008"):
            self.assertNotIn(excluded, by_tid)
        self.assertEqual(by_tid["SJc0046"]["note"], "2003-02-25 only")
        self.assertEqual(by_tid["jw14908"]["note"], "2018-05-12, 2018-05-19 only")
        for s85 in (
            "S85174", "S85175", "S85175b", "S85180", "S85202b", "S85207b",
            "S85279b", "S85279c", "S85283", "S85287", "S85292", "S85294", "S85294b",
        ):
            self.assertEqual(by_tid[s85]["note"], "T09 reductions used instead", s85)
        self.assertEqual(by_tid["J1wc5"]["note"], "")


if __name__ == "__main__":
    unittest.main()
