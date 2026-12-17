"""Archival image search, WCS repair, Gaia DR3 calibration, CADC SODA cutout & shift-and-stack utilities."""
import math
import os
import ssl
import time
import urllib.parse
import urllib.request
from pathlib import Path
import certifi
import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

SSL_CTX = ssl.create_default_context(cafile=certifi.where())

KERNEL_3x3 = np.array([
    [1.0, 2.0, 1.0],
    [2.0, 4.0, 2.0],
    [1.0, 2.0, 1.0],
], dtype=np.float32)


def radec_to_tan(ra, dec, ra0, dec0):
    """Gnomonic tangent-plane projection (xi, eta) in arcseconds relative to (ra0, dec0)."""
    ra_r, dec_r = np.deg2rad(ra), np.deg2rad(dec)
    ra0_r, dec0_r = np.deg2rad(ra0), np.deg2rad(dec0)
    dra = ra_r - ra0_r
    sin_d, cos_d = np.sin(dec_r), np.cos(dec_r)
    sin_d0, cos_d0 = np.sin(dec0_r), np.cos(dec0_r)
    denom = sin_d0 * sin_d + cos_d0 * cos_d * np.cos(dra)
    xi = (cos_d * np.sin(dra) / denom) * 206264.806247
    eta = ((cos_d0 * sin_d - sin_d0 * cos_d * np.cos(dra)) / denom) * 206264.806247
    return xi, eta


def clean_subaru_wcs(hdr):
    """Strip legacy Subaru Suprime-Cam PC00* / CDELT keywords so Astropy evaluates TPV distortion accurately."""
    h = hdr.copy()
    for k in ("PC001001", "PC001002", "PC002001", "PC002002", "CDELT1", "CDELT2"):
        if k in h:
            del h[k]
    if "PV1_0" in h or "PV1_1" in h:
        h["CTYPE1"] = "RA---TPV"
        h["CTYPE2"] = "DEC--TPV"
    return WCS(h)


def download_subaru_cadc(obs_id, out_dir):
    """Download a calibrated Subaru Suprime-Cam mosaic (SUPA*p.fits.fz) from public CADC SUBARUCADC."""
    from tempfile import TemporaryDirectory

    def complete(path):
        # Previously a dropped transfer over 100 kB counted as a cache hit. Check
        # the extension count and final FITS block without decompressing the CCDs.
        try:
            size = path.stat().st_size
            if size <= 100_000 or size % 2880:
                return False
            with fits.open(path, disable_image_compression=True) as hdul:
                if len(hdul) != 1 + int(hdul[0].header.get("NEXTEND", 10)):
                    return False
                last = hdul[-1].fileinfo()
                return last["datLoc"] + last["datSpan"] == size
        except (OSError, ValueError):
            return False

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{obs_id}p.fits.fz"
    if complete(out_path):
        return out_path
    url = f"https://cadc-west-01.canfar.net/raven/files/cadc:SUBARUCADC/{obs_id}p.fits.fz"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(3):
        try:
            with TemporaryDirectory(dir=out_dir) as tmp:
                path = Path(tmp) / "mosaic.fits.fz"
                with urllib.request.urlopen(req, timeout=180, context=SSL_CTX) as resp, path.open("wb") as f:
                    expected = resp.headers.get("Content-Length")
                    while chunk := resp.read(1024 * 1024):
                        f.write(chunk)
                    if expected and f.tell() != int(expected):
                        raise OSError(f"Incomplete CADC transfer for {obs_id}")
                if not complete(path):
                    raise OSError(f"Invalid or truncated FITS mosaic for {obs_id}")
                return path.replace(out_path)
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2.0 * (attempt + 1))


def download_cfht_soda_cutout(product_id, ra_deg, dec_deg, radius_arcsec, out_dir):
    """Fetch a calibrated CFHT MegaPrime FITS cutout via CADC SODA sync service."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{product_id}_{ra_deg:.4f}_{dec_deg:.4f}_{int(radius_arcsec)}s.fits"
    if out_path.exists() and out_path.stat().st_size > 10_000:
        return out_path
    rad_deg = radius_arcsec / 3600.0
    params = urllib.parse.urlencode({
        "ID": f"ivo://cadc.nrc.ca/CFHT?{product_id}/{product_id}",
        "CIRCLE": f"{ra_deg:.6f} {dec_deg:.6f} {rad_deg:.6f}",
    })
    url = f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?{params}"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=120, context=SSL_CTX) as resp:
                data = resp.read()
            if len(data) > 5_000 and data[:6] == b"SIMPLE":
                out_path.write_bytes(data)
                return out_path
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2.0 * (attempt + 1))
    return None


def extract_sources_sep(data, thresh=2.0, minarea=4, ap_r=3.5, gain=2.5):
    """Background-subtract a 2D image and extract sources with SEP + circular aperture photometry."""
    arr = np.ascontiguousarray(data, dtype=np.float32)
    mask = (~np.isfinite(arr)) | (arr == 0.0)
    clean = np.where(mask, 0.0, arr)
    bkg = sep.Background(clean, mask=mask, bw=64, bh=64, fw=3, fh=3)
    sub = np.ascontiguousarray(clean - bkg.back(), dtype=np.float32)
    rms = float(bkg.globalrms)
    sep.set_extract_pixstack(600000)
    objs = sep.extract(sub, thresh, err=rms, mask=mask, minarea=minarea, filter_kernel=KERNEL_3x3)
    if len(objs) == 0:
        return sub, rms, objs, np.array([]), np.array([])
    x = objs["x"].astype(np.float64)
    y = objs["y"].astype(np.float64)
    flux, ferr, _ = sep.sum_circle(sub, x, y, ap_r, err=rms, mask=mask, gain=gain)
    snr = np.where(ferr > 0, flux / ferr, 0.0)
    return sub, rms, objs, flux, snr


def lock_gaia_offset(ra_s, dec_s, flux_s, gaia_ra, gaia_dec, gaia_mag, ra_c, dec_c, box_arcsec=15.0):
    """Solve tangent-plane (dxi, deta) astrometric offset and photometric zeropoint against Gaia DR3."""
    xi_s, eta_s = radec_to_tan(ra_s, dec_s, ra_c, dec_c)
    xi_g, eta_g = radec_to_tan(gaia_ra, gaia_dec, ra_c, dec_c)
    dxi = (xi_g[:, None] - xi_s[None, :]).ravel()
    deta = (eta_g[:, None] - eta_s[None, :]).ravel()
    in_box = (np.abs(dxi) < box_arcsec) & (np.abs(deta) < box_arcsec)
    if np.sum(in_box) < 3:
        return None
    H, xe, ye = np.histogram2d(dxi[in_box], deta[in_box], bins=np.arange(-box_arcsec, box_arcsec + 0.5, 1.0))
    ix, iy = np.unravel_index(np.argmax(H), H.shape)
    ox, oy = 0.5 * (xe[ix] + xe[ix + 1]), 0.5 * (ye[iy] + ye[iy + 1])

    gtree = cKDTree(np.column_stack([xi_g, eta_g]))
    for tol in (2.5, 1.2):
        dist, idx = gtree.query(np.column_stack([xi_s + ox, eta_s + oy]))
        m = dist < tol
        if np.sum(m) < 4:
            break
        ox = float(np.median(xi_g[idx[m]] - xi_s[m]))
        oy = float(np.median(eta_g[idx[m]] - eta_s[m]))
    dist, idx = gtree.query(np.column_stack([xi_s + ox, eta_s + oy]))
    m = dist < 1.2
    n_match = int(np.sum(m))
    if n_match < 3:
        return None
    ast_rms = float(np.sqrt(np.mean(dist[m] ** 2)))
    zp = float(np.median(gaia_mag[idx[m]] + 2.5 * np.log10(np.maximum(flux_s[m], 1.0))))
    return {"ox": ox, "oy": oy, "zp": zp, "n_gaia": n_match, "ast_rms": ast_rms}


def shift_and_stack(frames, ra0, dec0, vra_arcsec_hr, vdec_arcsec_hr, t_ref_mjd, half_arcsec=30.0, pix_scale=0.187):
    """Resample and median/mean-combine calibrated frames along a trial velocity (vra, vdec)."""
    n_side = int(round((2.0 * half_arcsec) / pix_scale)) | 1
    offs = (np.arange(n_side) - n_side // 2) * pix_scale
    xi_grid, eta_grid = np.meshgrid(offs, offs)
    cosd = math.cos(math.radians(dec0))

    cube = []
    weights = []
    for fr in frames:
        dt_hr = (fr["mjd"] - t_ref_mjd) * 24.0
        # Sky position of each grid cell at frame epoch, minus Gaia tangent offset
        ra_g = ra0 + (xi_grid + vra_arcsec_hr * dt_hr - fr["ox"]) / (3600.0 * cosd)
        dec_g = dec0 + (eta_grid + vdec_arcsec_hr * dt_hr - fr["oy"]) / 3600.0
        px, py = fr["w"].all_world2pix(ra_g, dec_g, 0)
        samp = map_coordinates(fr["sub"], [py, px], order=1, mode="constant", cval=np.nan)
        cube.append(samp / max(fr["rms"], 1e-6))
        weights.append(1.0)
    stack = np.nanmedian(np.stack(cube, axis=0), axis=0)
    return stack, offs


def query_skybot(mjd_utc, ra_deg, dec_deg, radius_arcsec=60.0, observer="568"):
    """Query IMCCE SkyBoT cone search API (ssp.imcce.fr) for known solar system bodies."""
    jd = mjd_utc + 2400000.5
    params = urllib.parse.urlencode({
        "-ep": f"{jd:.6f}",
        "-ra": f"{ra_deg:.6f}",
        "-dec": f"{dec_deg:.6f}",
        "-rd": f"{radius_arcsec / 3600.0:.5f}",
        "-loc": observer,
        "-mime": "text",
        "-output": "basic",
        "-tscale": "UTC",
    })
    url = f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as resp:
        if resp.status == 204:
            return []
        txt = resp.read().decode("utf-8", errors="replace")
    if "No solar system object" in txt:
        return []
    if "# Flag: -" in txt or "|" not in txt:
        raise ValueError(f"Unexpected SkyBoT response: {txt[:200]}")
    hits = []
    for line in txt.splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("Flag") or "No solar system object" in line:
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) >= 8 and parts[0].lower() != "num":
            hits.append({
                "num": parts[0],
                "name": parts[1],
                "ra": parts[2],
                "dec": parts[3],
                "class": parts[4],
                "mv": parts[5],
                "sep_arcsec": float(parts[7]),
            })
    return hits
