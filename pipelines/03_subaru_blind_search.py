#!/usr/bin/env python3
"""Stage 3: Independent blind Subaru Suprime-Cam (2002–2003) CADC SUBARUCADC search.

Implements the public CADC SUBARUCADC pipeline used for the blind search:
  - Queries CADC TAP for calibrated Suprime-Cam frames (SUPA*p.fits.fz) in Jan 2002 & Feb-Mar 2003.
  - Downloads frames directly from CADC Raven (bypassing SMOKA).
  - Repairs legacy Suprime-Cam PC00*/CDELT WCS headers into accurate Astropy TPV (~0.03" Gaia RMS).
  - Repairs PHOTZP=0 CCDs using per-exposure median zeropoints (the Run 2 high-recall fix).
  - Extracts all 10 CCDs with SEP + circular aperture photometry into compact .npz catalogs.
"""
import argparse
import ssl
import sys
import urllib.parse
import urllib.request
from pathlib import Path
import certifi
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from jovian_moons.config import WORK_DIR
from jovian_moons.imaging import clean_subaru_wcs, download_subaru_cadc, extract_sources_sep

SSL_CTX = ssl.create_default_context(cafile=certifi.where())
CADC_TAP_URL = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def query_cadc_subaru():
    """Query CADC TAP for Jan 2002 and Feb-Mar 2003 Subaru Suprime-Cam calibrated Jupiter frames."""
    adql = (
        "SELECT o.observationID, o.target_name, p.time_bounds_lower, p.time_exposure, "
        "p.energy_bandpassName, p.position_bounds_cval1, p.position_bounds_cval2 "
        "FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "WHERE o.collection = 'SUBARUCADC' AND p.calibrationLevel = 2 "
        "AND ((p.time_bounds_lower BETWEEN 52280 AND 52292) "
        "  OR (p.time_bounds_lower BETWEEN 52670 AND 52710)) "
        "AND (UPPER(o.target_name) LIKE '%JUP%' OR UPPER(o.target_name) LIKE '%JOV%') "
        "ORDER BY p.time_bounds_lower"
    )
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "tsv", "QUERY": adql})
    req = urllib.request.Request(f"{CADC_TAP_URL}?{params}", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as resp:
        return resp.read().decode("utf-8", errors="replace")


def extract_subaru_mosaic(fits_path, out_npz):
    """Extract all 10 Suprime-Cam CCDs with TPV WCS repair and PHOTZP=0 fallback."""
    ras, decs, mags, snrs, ccds = [], [], [], [], []
    mjd_mid = exptime = None
    valid_zps = []
    ccd_raw = []

    with fits.open(fits_path, memmap=False) as hdul:
        for idx in range(1, len(hdul)):
            h = hdul[idx]
            if h.data is None:
                continue
            hdr = h.header
            if mjd_mid is None:
                mjd_s = float(hdr.get("MJD-STR", hdr.get("MJD", 0.0)))
                exptime = float(hdr.get("EXPTIME", 0.0))
                mjd_mid = mjd_s + 0.5 * exptime / 86400.0
            zp = float(hdr.get("PHOTZP", 0.0))
            if 20.0 < zp < 35.0:
                valid_zps.append(zp)
            ccd_raw.append((idx, h.data, hdr, zp))

        fallback_zp = float(np.median(valid_zps)) if valid_zps else 27.5
        for idx, data, hdr, zp in ccd_raw:
            zp_use = zp if (20.0 < zp < 35.0) else fallback_zp
            sub, rms, objs, flux, snr = extract_sources_sep(data, thresh=2.0, minarea=4, ap_r=3.5, gain=2.5)
            if len(objs) == 0:
                continue
            ny, nx = data.shape
            keep = (objs["x"] > 5) & (objs["x"] < nx - 6) & (objs["y"] > 5) & (objs["y"] < ny - 6) & (snr >= 3.5) & (flux > 0)
            if not np.any(keep):
                continue
            w = clean_subaru_wcs(hdr)
            ra, dec = w.all_pix2world(objs["x"][keep], objs["y"][keep], 0)
            mag = zp_use - 2.5 * np.log10(flux[keep] / max(exptime, 1.0))
            ras.append(ra)
            decs.append(dec)
            mags.append(mag)
            snrs.append(snr[keep])
            ccds.append(np.full(int(np.sum(keep)), idx, dtype=np.int16))

    out_npz = Path(out_npz)
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_npz,
        mjd=float(mjd_mid or 0.0),
        exptime=float(exptime or 0.0),
        ra=np.concatenate(ras) if ras else np.array([]),
        dec=np.concatenate(decs) if decs else np.array([]),
        mag=np.concatenate(mags) if mags else np.array([]),
        snr=np.concatenate(snrs) if snrs else np.array([]),
        ccd=np.concatenate(ccds) if ccds else np.array([]),
    )
    return out_npz


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--query-cadc", action="store_true", help="Query CADC TAP for 2002-2003 Subaru Jupiter frames")
    ap.add_argument("--extract-obs", default=None, help="Download & extract one Subaru obs_id (e.g. SUPA0018418)")
    ap.add_argument("--work-dir", default=str(WORK_DIR / "subaru_blind"), help="Working directory for FITS & catalogs")
    args = ap.parse_args()

    wdir = Path(args.work_dir)
    wdir.mkdir(parents=True, exist_ok=True)

    if args.query_cadc:
        print("Querying CADC TAP SUBARUCADC for Jan 2002 & Feb-Mar 2003 Jupiter observations...")
        tsv = query_cadc_subaru()
        out_tsv = wdir / "subaru_frames.tsv"
        out_tsv.write_text(tsv, encoding="utf-8")
        n_rows = max(0, len(tsv.strip().splitlines()) - 1)
        print(f"Saved {n_rows} Subaru Suprime-Cam frames to {out_tsv}")
        return

    if args.extract_obs:
        print(f"Downloading {args.extract_obs}p.fits.fz from public CADC SUBARUCADC...")
        fp = download_subaru_cadc(args.extract_obs, wdir / "fits")
        out_npz = wdir / "catalogs" / f"{args.extract_obs}.npz"
        extract_subaru_mosaic(fp, out_npz)
        d = np.load(out_npz)
        print(f"Extracted {len(d['ra'])} sources (MJD={d['mjd']:.5f}) -> {out_npz}")
        return

    ap.print_help()


if __name__ == "__main__":
    main()
