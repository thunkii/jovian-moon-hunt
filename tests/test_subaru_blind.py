"""Offline checks for the blind/review boundary and the actual search algorithm."""
from contextlib import redirect_stdout, redirect_stderr
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from jovian_moons import subaru
from jovian_moons.config import ASTROMETRY_DIR
from jovian_moons.mpc import parse_mpc80_file
from jovian_moons.subaru_review import replay_review, reviewed_tracks

SCRIPT = Path(__file__).resolve().parents[1] / "pipelines/03_subaru_blind_search.py"
spec = importlib.util.spec_from_file_location("pipeline", SCRIPT)
cli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cli)
ARCHIVE = ASTROMETRY_DIR / "subaru_blind_all.txt"
REFERENCE = ASTROMETRY_DIR / "jmrd_all_combined.txt"


class BlindSearchTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.cat = self.work / "catalogs"
        self.cat.mkdir()

    def visits(self, offsets, missed=()):
        # Stationary grid plus one moving source, with no catalog of known objects.
        t0 = 52675.3
        center = subaru.jupiter(t0)[:2] + [0.7, 0.5]
        for i, hours in enumerate(offsets):
            t = t0 + hours / 24
            ra, dec = center + subaru.jupiter(t)[:2] - subaru.jupiter(t0)[:2]
            stars = np.linspace(-0.15, 0.15, 24)
            x, y = center[0] + stars, center[1] - stars
            if i not in missed:
                x, y = np.r_[x, ra], np.r_[y, dec]
            ones = np.ones(len(x))
            oid = f"SUPA{i:07d}"
            np.savez(self.cat / f"{oid}.npz", obs_id=oid, mjd=t, ra=x, dec=y,
                     x=ones, y=ones, ccd=ones, mag=23*ones, snr=12*ones,
                     peak=30*ones, r50=2*ones, elong=ones)
        return list(subaru.find_tracks(self.cat.glob("*.npz")))

    def test_all_layers_and_stationary_veto(self):
        for offsets, missed, expected in [
            ([0, 0.4, 0.8, 0.85], [1], "L1_triplet"),  # not first, middle, last
            ([0, 0.4, 0.8, 24, 24.8], [], "L1_triplet_2n"),
            ([0, 0.8, 24, 24.8], [], "L2_2n_4plus"),
            ([0, 0.8, 24], [], "L3_2n_2plus1"),
            ([0, 0.8], [], "L4_n2_only_pair"),
            ([0, 0.4, 0.8], [0], "L5_any_pair"),
        ]:
            with self.subTest(expected=expected):
                for path in self.cat.glob("*.npz"):
                    path.unlink()
                found = self.visits(offsets, missed)
                self.assertEqual([t["layer"] for t in found], [expected])
                self.assertEqual(len(found[0]["obs"]), len(offsets)-len(missed))

    def test_search_no_external_astrometry_and_horizons_veto(self):
        tr, = self.visits([0, .5, 1])
        with patch.object(cli, "parse_mpc80_file", side_effect=AssertionError), redirect_stdout(io.StringIO()):
            cli.run_blind_search(self.work)
            path = self.work / "blind_candidates_mpc80.txt"
            candidate, = parse_mpc80_file(path).values()
            self.assertEqual([o["note"] for o in candidate], ["* C", "  C", "  C"])
            # A distant ephemeris coincidence alone isn't enough: its rate must agree.
            table = {k: [o[k] for o in tr["obs"]] for k in ("mjd", "ra", "dec")}
            table["dec"] = [d + 60/3600 for d in table["dec"]]
            ephem = self.work / "known_moons_0203_ephem.json"
            ephem.write_text(json.dumps({"2003": {"1": dict(table, name="test")}}))
            self.assertIsNone(cli.match_known_moon(dict(tr, vra=0), cli.known_splines(ephem)))
            cli.run_blind_search(self.work)
            self.assertEqual(path.read_text(), "")
            data = json.loads((self.work / "blind_candidates.json").read_text())
            self.assertEqual(data["known_recovered"], ["test"])
            self.assertEqual(data["known_tracks"][0]["obs"], tr["obs"])

    def test_batched_skybot_veto_cache_and_failure(self):
        tracks = [{"obs": [dict(mjd=52675.3, ra=ra, dec=18)]} for ra in (135, 135.1)]
        hit = {"ra": "09 00 00.00", "dec": "+18 00 00.0", "sep_arcsec": 170}
        with patch.object(cli, "query_skybot", return_value=[hit]) as query, redirect_stdout(io.StringIO()):
            cli.vet_candidates(tracks, self.work)
            cli.vet_candidates(tracks, self.work)
            query.assert_called_once()
            self.assertLess(tracks[0]["skybot"][0]["sep_arcsec"], 0.01)
            self.assertEqual(tracks[1]["skybot"], [])
            query.side_effect = OSError("offline")
            with self.assertRaises(OSError):
                cli.vet_candidates(tracks[:1], self.work)
            self.assertEqual(len(list((self.work / "skybot").glob("*.json"))), 1)

    def test_query_includes_non_jupiter_target_names(self):
        tsv = b"obs_id\ttarget_name\nSUPA0008193\t1A\nSUPA0008194\tMACS123\n"
        with patch("urllib.request.urlopen", return_value=io.BytesIO(tsv)):
            (self.work / "subaru_frames.tsv").write_text(cli.query_cadc_subaru())
        self.assertEqual(cli.inventory(self.work), {"SUPA0008193": "1A"})
        with self.assertRaisesRegex(SystemExit, "extract-all"):
            cli.run_blind_search(self.work)

    def test_horizons_error_does_not_replace_a_valid_cache(self):
        cache = self.work / "known.json"
        cache.write_text("previous")
        with patch.object(cli, "horizons_query", return_value="503: unavailable"):
            with self.assertRaisesRegex(ValueError, "Incomplete Horizons"):
                cli.fetch_all_known_0203_ephems(cache)
        self.assertEqual(cache.read_text(), "previous")

    def test_missing_search_output_never_uses_archive(self):
        for extra in ([], ["--blind-file", str(self.work / "bad.txt")]):
            args = [str(SCRIPT), "--crossmatch", str(REFERENCE), "--work-dir", str(self.work), *extra]
            with patch.object(sys, "argv", args), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                cli.main()
        with self.assertRaisesRegex(ValueError, "expected one blind track"):
            reviewed_tracks([])

    def test_inconsistent_pair_is_not_rescued_by_extrapolation(self):
        def write(path, drift):
            obs = [dict(mjd=52675.3 + i/24, ra=137 - i*0.005,
                        dec=18 + i*drift/3600, mag=23) for i in range(2)]
            cli.write_candidates(path, [dict(desig="pair", obs=obs)])

        with redirect_stdout(io.StringIO()):
            a, b = self.work / "a", self.work / "b"
            write(a, 0)
            write(b, 6)
            self.assertEqual(cli.crossmatch_catalogs(a, b), {})

    def test_archive_round_trip_and_independent_comparison(self):
        archive = parse_mpc80_file(ARCHIVE)
        self.assertEqual(len(archive), 18)
        self.assertEqual(sum(map(len, archive.values())), 79)
        self.assertEqual([o["stn"] for o in archive["S03B006"]], ["T09"] * 4)
        path = self.work / "roundtrip.txt"
        with redirect_stdout(io.StringIO()):
            cli.write_candidates(path, [dict(desig=name, obs=obs) for name, obs in archive.items()])
            self.assertEqual(path.read_bytes(), ARCHIVE.read_bytes())
            matches = cli.crossmatch_catalogs(path, REFERENCE)
        self.assertEqual(matches, {
            "S02B002": "JMRD204", "S02B003": "JMRD214", "S03B001": "JMRD233",
            "S03B002": "JMRD236", "S03B004": "JMRD258", "S03B005": "JMRD231",
            "S03B007": "JMRD261", "S03B008": "JMRD251", "S03B010": "JMRD242",
            "S03B011": "JMRD227", "S03B012": "JMRD224", "S03B014": "JMRD256",
        })

    @unittest.skipUnless(os.getenv("JOVIAN_TEST_SURVEY"), "requires a complete cached survey")
    def test_whole_survey(self):
        cache = Path(os.environ["JOVIAN_TEST_SURVEY"])
        for name in ("catalogs", "stamps", "soda_tmp", "subaru_frames.tsv", "known_moons_0203_ephem.json"):
            if name == "catalogs":
                self.cat.rmdir()
            (self.work / name).symlink_to((cache / name).resolve())
        with patch("urllib.request.urlopen", side_effect=AssertionError("cache miss")), redirect_stdout(io.StringIO()):
            cli.run_blind_search(self.work)
            data = json.loads((self.work / "blind_candidates.json").read_text())
            tracks = data["known_tracks"] + data["unknown_candidates"]
            reviewed = replay_review(self.work, tracks)
            artifact = next(r for r in reviewed if r["desig"] == "S03B006")
            self.assertEqual(artifact["review_note"], "imaging artifact")
            self.assertIn(artifact["seed"], {t["desig"] for t in data["unknown_candidates"]})
            path = self.work / "reviewed.txt"
            cli.write_candidates(path, reviewed)
        self.assertEqual(path.read_bytes(), ARCHIVE.read_bytes())
