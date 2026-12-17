"""Suprime-Cam catalogue extraction for the Subaru blind search."""
from pathlib import Path
from tempfile import TemporaryDirectory
import warnings

import numpy as np
import sep
from astropy.io import fits

from .imaging import KERNEL_3x3, clean_subaru_wcs


def _measure_ccd(data, obs_id, chip):
    """Return step2 photometry and the median stellar FWHM (arcsec), or None."""
    data = np.ascontiguousarray(data, dtype=np.float32)
    ny, nx = data.shape
    mask = ~np.isfinite(data) | (data == 0)
    if mask.mean() > 0.95:
        return None
    sub = np.where(mask, 0.0, data)
    try:
        bkg = sep.Background(sub, mask=mask, bw=64, bh=64, fw=3, fh=3)
        rms = float(bkg.globalrms)
        if not np.isfinite(rms) or rms <= 0:
            return None
        sub -= bkg.back()
        sep.set_extract_pixstack(600000)
        objs = sep.extract(
            sub, 2.0, err=rms, mask=mask, minarea=4, filter_kernel=KERNEL_3x3,
            deblend_nthresh=32, deblend_cont=0.005,
        )
    except Exception as exc:
        # SEP reports a saturated object's pixel-stack overflow as plain Exception.
        warnings.warn(f"{obs_id} CCD {chip}: SEP failed: {exc}")
        return None
    x, y = objs["x"], objs["y"]
    objs = objs[(x > 5) & (x < nx - 6) & (y > 5) & (y < ny - 6)]
    if not len(objs):
        return None

    # Measure SNR in the small aperture; use the large one for aperture correction.
    x, y = objs["x"].astype(float), objs["y"].astype(float)
    flux, err, _ = sep.sum_circle(sub, x, y, 3.5, err=rms, mask=mask, gain=2.5)
    large, _, flag = sep.sum_circle(sub, x, y, 7.0, err=rms, mask=mask, gain=2.5)
    snr = np.divide(flux, err, out=np.zeros_like(flux), where=err > 0)
    peak = objs["peak"].astype(float)
    keep = (flux > 0) & (snr >= 3.5) & (peak / np.maximum(flux, 1e-6) < 0.65)
    if not keep.any():
        return None

    # Reject sharp cosmic rays. Retain original array indices until the final cut.
    idx = np.flatnonzero(keep)
    r50, _ = sep.flux_radius(
        sub, x[idx], y[idx], np.full(len(idx), 8.0), 0.5,
        normflux=np.maximum(large[idx], flux[idx]),
    )
    good = np.isfinite(r50) & (r50 >= 0.75)
    if not good.any():
        return None
    idx, r50 = idx[good], r50[good]
    objs, x, y = objs[idx], x[idx], y[idx]
    flux, large, flag = flux[idx], large[idx], flag[idx]
    peak, snr = peak[idx], snr[idx]

    xw, yw, wflag = sep.winpos(sub, x, y, np.clip(r50, 1.0, 3.0))
    use_win = (wflag == 0) & np.isfinite(xw) & np.isfinite(yw) & (np.hypot(xw - x, yw - y) < 2)
    stars = (
        (snr > 25) & (snr < 400) & (peak < 22000) & (flag == 0)
        & (large > flux) & (r50 > 1) & (r50 < 4.5)
    )
    apcorr, fwhm = 0.20, None
    if stars.sum() >= 5:
        apcorr = np.clip(np.median(2.5 * np.log10(large[stars] / flux[stars])), 0, 1)
        fwhm = np.median(2.0 * r50[stars]) * 0.20

    sources = dict(
        x=np.where(use_win, xw, x), y=np.where(use_win, yw, y),
        snr=snr, peak=peak, r50=r50, elong=objs["a"] / np.maximum(objs["b"], 0.3),
    )
    return sources, flux, apcorr, fwhm


def extract_subaru_mosaic(fits_path, out_npz, obs_id="", target=""):
    """Extract a calibrated mosaic, storing run2-ready photometry and frame metadata."""
    catalogs, zps, seeing = [], [], []
    mjd = None
    with fits.open(fits_path, memmap=False) as hdul:
        for idx, hdu in enumerate(hdul[1:], start=1):
            if hdu.data is None:
                continue
            hdr = hdu.header
            if mjd is None:
                start = float(hdr.get("MJD-STR", hdr.get("MJD", 0.0)))
                exptime = float(hdr.get("EXPTIME", 0.0))
                end = float(hdr.get("MJD-END", start + exptime / 86400.0))
                mjd = 0.5 * (start + end)
            measured = _measure_ccd(hdu.data, obs_id, idx)
            del hdu.data  # release the decompressed image before loading the next one
            if measured is None:
                continue
            cols, flux, apcorr, fwhm = measured
            if fwhm is not None:
                seeing.append(fwhm)
            zp = float(hdr.get("PHOTZP", 33.0))
            zps.append(zp)
            # PHOTZP is calibrated for integrated counts, not counts per second.
            cols["mag"] = -2.5 * np.log10(flux) + zp - apcorr
            try:
                wcs = clean_subaru_wcs(hdr)
                ra, dec = wcs.all_pix2world(cols["x"], cols["y"], 0)
            except (ValueError, RuntimeError) as exc:
                warnings.warn(f"{obs_id} CCD {idx}: WCS failed: {exc}")
                continue
            valid = np.isfinite(ra) & np.isfinite(dec)
            if valid.any():
                catalog = {k: v[valid].astype(np.float32) for k, v in cols.items()}
                catalog.update(ra=ra[valid], dec=dec[valid], ccd=np.full(valid.sum(), idx, dtype=np.int16))
                catalogs.append(catalog)

    if not catalogs:
        raise RuntimeError(f"No sources extracted from {obs_id or fits_path}")
    # Reproduce run2_high_recall.load_and_fix_catalog: the frame median includes
    # zeroes, and the magnitude cut acts on the original float32 step2 values.
    zp_med = float(np.median(zps))
    for catalog in catalogs:
        mag = catalog["mag"].astype(float)
        if np.median(mag) < 10.0:
            mag += zp_med
        catalog["mag"] = mag
    combined = {key: np.concatenate([c[key] for c in catalogs]) for key in catalogs[0]}
    out_npz = Path(out_npz)
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out_npz.parent) as tmp:
        path = Path(tmp) / "catalog.npz"
        np.savez_compressed(
            path, obs_id=str(obs_id), target=str(target), mjd=mjd, exptime=exptime,
            ra_med=np.median(combined["ra"]), dec_med=np.median(combined["dec"]),
            fwhm_arcsec=np.median(seeing) if seeing else 0.7, zp_med=zp_med, **combined,
        )
        path.replace(out_npz)
    return out_npz
