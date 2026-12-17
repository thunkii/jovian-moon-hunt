"""Offline CFHT replay checks: no archive requests or measured moon positions."""
import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from jovian_moons import cfht_followup as cfht


class FollowupTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def test_bad_soda_reply_does_not_poison_cache(self):
        request = cfht.REVIEW["S03B001"][0]
        product = request.products[0]
        with patch("urllib.request.urlopen", return_value=io.BytesIO(b"not FITS")):
            with self.assertRaises(OSError):
                cfht._cutout(self.directory, product, request.circle)
        self.assertEqual(list(self.directory.iterdir()), [])

    def test_incomplete_tracklet_stops_before_fetching(self):
        with patch("urllib.request.urlopen") as fetch:
            with self.assertRaises(ValueError):
                cfht.follow_up(self.directory, "S03B003", [{"mjd": 52676.1}] * 3)
            fetch.assert_not_called()

    def test_locus_has_gaps_and_clips_at_grid_edges(self):
        grid = np.arange(-4., 5.)
        mask = cfht._locus(grid, [(-4.5, 0), (4.5, 0)], 1.)
        self.assertEqual(np.argwhere(mask).tolist(), [[4, 0], [4, 8]])

    def test_shift_stack_and_independent_centroids(self):
        center = (135., 18.)
        wcs = WCS(naxis=2)
        wcs.wcs.crpix = [101, 101]
        wcs.wcs.crval = center
        wcs.wcs.cdelt = [cfht.SCALE / 3600] * 2
        wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        stars = np.array([[23, 21], [122, 39], [50, 170], [171, 114]])
        # In tangent coordinates Gaia is shifted by (+2, -3) detector pixels.
        gaia_xy = stars + [2, -3]
        gaia = (*wcs.all_pix2world(*gaia_xy.T, 0), np.full(len(stars), 18.))
        times = np.array([-0.25, 0., 0.25])
        rate = np.array([-80, 20]) * cfht.SCALE
        displacements = times[:, None] * rate
        rng = np.random.default_rng(11)
        y, x = np.mgrid[:201, :201]

        def source(px, py):
            return np.exp(-((x - px)**2 + (y - py)**2) / (2 * 1.3**2))

        frames = []
        for i, hour in enumerate(times):
            image = rng.normal(1000, 5, x.shape)
            for point in stars:
                image += 800 * source(*point)
            if i == 0:
                image[95, 75] += 10000
            image += 40 * source(*([98, 103] + displacements[i] / cfht.SCALE))
            header = wcs.to_header()
            header.update(EXPNUM=i + 1, MJDATE=52694 + hour / 24, EXPTIME=140.)
            path = self.directory / f"{i}.fits"
            fits.writeto(path, image.astype(np.float32), header)
            frame = cfht._calibrate(path, f"{i + 1}p", center, gaia)
            np.testing.assert_allclose(frame.shift, [2*cfht.SCALE, -3*cfht.SCALE], atol=0.015)
            self.assertAlmostEqual(frame.mjd, header["MJDATE"] + 70 / 86400)
            frames.append(frame)

        hits = cfht._search(frames, center, rate, [(0, 0)], 14, 7, 21.25, False, False)
        detections = next(hits)
        self.assertEqual(len(detections), 3)
        for det, delta in zip(detections, displacements):
            self.assertEqual(det["stn"], "T14")
            self.assertTrue(det["indep"])
            self.assertAlmostEqual(det["mag"], 21.25, delta=0.25)
            measured = cfht.radec_to_tan(det["ra"], det["dec"], *center)
            np.testing.assert_allclose(measured, delta, atol=0.06)


if __name__ == "__main__":
    unittest.main()
