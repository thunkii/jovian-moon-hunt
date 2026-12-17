"""Offline tests for the Suprime-Cam blind-search catalogue and FITS cache."""
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import sep
from astropy.io import fits

from jovian_moons.imaging import download_subaru_cadc
from jovian_moons.subaru_extraction import extract_subaru_mosaic


def mosaic():
    y, x = np.mgrid[:192, :192]
    image = np.random.default_rng(42).normal(1000, 3, x.shape)
    for x0 in (32, 96, 160):
        for y0 in (32, 96, 160):
            image += 500 * np.exp(-((x - x0)**2 + (y - y0)**2) / (2 * 1.6**2))
    image[64, 64] += 5000  # single hot pixel
    image[0, :] = np.nan
    hdr = fits.Header({
        "MJD-STR": 52675.0, "MJD-END": 52675.00254, "EXPTIME": 220,
        "DATE-END": "2003-02-05T00:03:39.456",
        "CRVAL1": 137.0, "CRVAL2": 17.0, "CRPIX1": 97, "CRPIX2": 97,
        "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
        "CD1_1": -0.20 / 3600, "CD2_2": 0.20 / 3600,
        "PC001001": -1.0, "PC002002": 1.0, "CDELT1": 1.0, "CDELT2": 1.0,
        "PV1_1": 1.0, "PV2_1": 1.0,
    })
    hdus = fits.HDUList([fits.PrimaryHDU()])
    for zp in (33.0, 34.0, 0.0):
        hdr["PHOTZP"] = zp
        hdus.append(fits.ImageHDU(image.astype(np.float32), header=hdr))
    hdus[0].header["NEXTEND"] = 3
    return hdus


class ExtractionTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.image = self.root / "mosaic.fits"
        self.output = self.root / "catalogs" / "test.npz"

    def test_windowed_astrometry_and_frame_zeropoint(self):
        mosaic().writeto(self.image)
        result = extract_subaru_mosaic(self.image, self.output, "test", "Jupiter")
        self.assertEqual(result, self.output)
        with np.load(result) as d:
            self.assertEqual(d["obs_id"], "test")
            self.assertEqual(d["target"], "Jupiter")
            self.assertEqual(d["exptime"], 220)
            self.assertAlmostEqual(d["mjd"].item(), 52675.00127, places=9)
            self.assertEqual(d["ra_med"], np.median(d["ra"]))
            self.assertEqual(d["dec_med"], np.median(d["dec"]))
            self.assertEqual(d["zp_med"], 33.0)  # include zeros in the run2 median
            self.assertTrue(np.all(d["snr"] >= 3.5))
            self.assertTrue(np.all(d["r50"] >= 0.75))
            self.assertTrue(np.all(d["peak"] < 1000))
            self.assertTrue(np.all(d["elong"] > 0))
            center = np.hypot(d["x"] - 96, d["y"] - 96) < 0.05
            np.testing.assert_array_equal(d["ccd"][center], [1, 2, 3])
            np.testing.assert_allclose(d["ra"][center], 137, atol=3e-6, rtol=0)
            np.testing.assert_allclose(d["dec"][center], 17, atol=3e-6, rtol=0)
            west = np.hypot(d["x"] - 160, d["y"] - 96) < 0.05
            self.assertEqual(west.sum(), 3)
            separation = (137 - d["ra"][west]) * np.cos(np.radians(17)) * 3600
            np.testing.assert_allclose(separation, 64 * 0.20, atol=0.01)
            # Corrected magnitudes are based on total counts, not counts/second.
            expected = np.array([33., 34., 33.]) - 2.5 * np.log10(500 * 2 * np.pi * 1.6**2)
            np.testing.assert_allclose(d["mag"][center], expected, atol=0.025)

    def test_bad_ccd_does_not_discard_other_chips(self):
        mosaic().writeto(self.image)
        extract = sep.extract

        def fail_first(*args, **kwargs):
            if mocked.call_count == 1:
                raise Exception("internal pixel buffer full")
            return extract(*args, **kwargs)

        with patch("sep.extract", side_effect=fail_first) as mocked:
            with self.assertWarnsRegex(UserWarning, "CCD 1: SEP failed"):
                extract_subaru_mosaic(self.image, self.output)
        with np.load(self.output) as d:
            np.testing.assert_array_equal(np.unique(d["ccd"]), [2, 3])

    def test_empty_mosaic_does_not_replace_a_catalog(self):
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((32, 32)))]).writeto(self.image)
        self.output.parent.mkdir()
        self.output.write_bytes(b"existing")
        with self.assertRaisesRegex(RuntimeError, "No sources"):
            extract_subaru_mosaic(self.image, self.output)
        self.assertEqual(self.output.read_bytes(), b"existing")

    def test_interrupted_write_preserves_prior_catalog(self):
        mosaic().writeto(self.image)
        self.output.parent.mkdir()
        self.output.write_bytes(b"existing")

        def fail_save(path, **kwargs):
            path.write_bytes(b"partial")
            raise OSError("disk full")

        with patch("numpy.savez_compressed", side_effect=fail_save):
            with self.assertRaisesRegex(OSError, "disk full"):
                extract_subaru_mosaic(self.image, self.output)
        self.assertEqual(self.output.read_bytes(), b"existing")
        self.assertEqual(list(self.output.parent.iterdir()), [self.output])

    @patch("jovian_moons.imaging.time.sleep")
    @patch("urllib.request.urlopen")
    def test_partial_download_not_cached(self, urlopen, sleep):
        mosaic().writeto(self.image)
        data = self.image.read_bytes()
        cache = self.root / "testp.fits.fz"

        def response(body):
            stream = io.BytesIO(body)
            stream.headers = {"Content-Length": str(len(body))}
            return stream

        # Truncate on an HDU boundary: this still looks like a readable FITS file.
        with fits.open(self.image) as hdul:
            partial = data[:hdul[-1].fileinfo()["hdrLoc"]]
        urlopen.side_effect = [response(partial) for _ in range(3)]
        with self.assertRaisesRegex(OSError, "truncated"):
            download_subaru_cadc("test", self.root)
        self.assertFalse(cache.exists())
        cache.write_bytes(partial)  # invalid cache from an older run
        urlopen.side_effect = [response(data)]
        self.assertEqual(download_subaru_cadc("test", self.root), cache)
        self.assertEqual(cache.read_bytes(), data)
        self.assertEqual(download_subaru_cadc("test", self.root), cache)
        self.assertEqual(urlopen.call_count, 4)
