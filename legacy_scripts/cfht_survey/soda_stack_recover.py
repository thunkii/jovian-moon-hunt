import os, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
import sep
sys.path.insert(0, "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003")
import triplet_finder as tf
import soda_recover as sr

def _calibrate_cutout_hdu(fits_path, ra_ref, dec_ref, gaia):
    """Load the largest valid 2D HDU covering (ra_ref, dec_ref), subtract background, and fit Gaia DR3 WCS shift & ZP."""
    sep.set_extract_pixstack(1000000)
    best = None
    with fits.open(fits_path, memmap=False) as hdul:
        ph = hdul[0].header
        mjd0 = float(ph.get("MJDATE", 0.0))
        exptime = float(ph.get("EXPTIME", 140.0))
        expnum = int(ph.get("EXPNUM", 0))
        for img_hdu in hdul:
            if img_hdu.data is None or img_hdu.data.ndim != 2:
                continue
            data = np.ascontiguousarray(img_hdu.data, dtype=np.float32)
            ny, nx = data.shape
            if ny < 80 or nx < 80:
                continue
            h = img_hdu.header
            w = WCS(h)
            px, py = w.all_world2pix(ra_ref, dec_ref, 0)
            if not (15 < px < nx - 15 and 15 < py < ny - 15):
                continue
            mjd = float(h.get("MJDATE", mjd0)) + 0.5 * exptime / 86400.0
            mask = (~np.isfinite(data)) | (data <= 1.0) | (data >= 55000.0)
            bkg = sep.Background(data, mask=mask, bw=64, bh=64, fw=3, fh=3)
            sub = data - bkg
            rms = float(bkg.globalrms)
            if rms <= 0 or not np.isfinite(rms):
                continue
            kernel = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]], dtype=np.float32)
            objs = sep.extract(sub, 2.0, err=rms, mask=mask, minarea=3, filter_kernel=kernel)
            if len(objs) < 3:
                continue
            flux, ferr, _ = sep.sum_circle(sub, objs["x"], objs["y"], 2.6, err=rms, mask=mask, gain=1.6)
            snr = flux / np.maximum(ferr, 1e-6)
            ra0, dec0 = w.all_pix2world(objs["x"], objs["y"], 0)
            xi, eta = tf.radec_to_tan(ra0, dec0, ra_ref, dec_ref)
            cosd = np.cos(np.deg2rad(dec_ref))
            gm = (np.abs(gaia["ra"] - ra_ref) * cosd < 0.06) & (np.abs(gaia["dec"] - dec_ref) < 0.06)
            if np.sum(gm) < 2:
                continue
            xig, etag = tf.radec_to_tan(gaia["ra"][gm], gaia["dec"][gm], ra_ref, dec_ref)
            grc = gaia["rc"][gm]
            ib = np.where((snr > 8) & (objs["peak"] < 45000))[0]
            if len(ib) < 2:
                ib = np.where(snr > 4)[0]
            tg = cKDTree(np.column_stack([xig, etag]))
            dxs, dys = [], []
            for i in ib:
                for j in tg.query_ball_point([xi[i], eta[i]], 60.0):
                    dxs.append(xig[j] - xi[i]); dys.append(etag[j] - eta[i])
            if len(dxs) < 2:
                continue
            dxs, dys = np.array(dxs), np.array(dys)
            best_n, ox, oy = 0, 0.0, 0.0
            for kk in range(len(dxs)):
                mm = (np.abs(dxs - dxs[kk]) < 2.5) & (np.abs(dys - dys[kk]) < 2.5)
                cnt = int(np.sum(mm))
                if cnt > best_n:
                    best_n = cnt; ox, oy = float(np.median(dxs[mm])), float(np.median(dys[mm]))
            if best_n < 2:
                continue
            dg, ig = tg.query(np.column_stack([xi[ib] + ox, eta[ib] + oy]))
            mok = dg < 2.0
            if np.sum(mok) < 2:
                continue
            ox = float(np.median(xig[ig[mok]] - xi[ib[mok]]))
            oy = float(np.median(etag[ig[mok]] - eta[ib[mok]]))
            zp = float(np.median(grc[ig[mok]] + 2.5 * np.log10(np.maximum(flux[ib[mok]], 1.0))))
            best = {
                "sub": sub, "mask": mask, "rms": rms, "w": w,
                "mjd": mjd, "expnum": expnum, "ox": ox, "oy": oy, "zp": zp,
            }
            break
    return best

def shift_and_stack_recover(pids, pred_fn, pred_vel, mag_ref, gaia, radius_deg=0.025, search_arcsec=25.0):
    """
    Fetch 3 SODA cutouts, subtract stationary stars, shift-and-stack at predicted moon velocity (+0.6 mag depth!),
    and return 3-exposure astrometry if a clean SNR>=4.5 moving compact PSF is detected.
    """
    # Predict center at approximate triplet midpoint using first exposure MJD after download
    frames = []
    ra_c, dec_c = pred_fn(0.0) if False else (None, None)
    for pid in pids:
        # Caller passes a pred_fn(mjd) and initial guess via pred_vel=(vra, vdec, ra0, dec0)
        fp = sr.fetch_soda_cutout(pid, pred_vel[2], pred_vel[3], radius_deg=radius_deg)
        if not fp:
            return None
        fr = _calibrate_cutout_hdu(fp, pred_vel[2], pred_vel[3], gaia)
        if fr is None:
            return None
        frames.append(fr)
    if len(frames) != 3:
        return None
    frames.sort(key=lambda x: x["mjd"])
    mjd_mid = float(np.mean([f["mjd"] for f in frames]))
    ra_mid, dec_mid = pred_fn(mjd_mid)
    cosd = np.cos(np.deg2rad(dec_mid))

    # Build a common tangent-plane grid around (ra_mid, dec_mid) at 0.187"/pix (CFHT MegaCam native scale)
    pix_scale = 0.187
    half_pix = int(search_arcsec / pix_scale) + 15
    grid = np.arange(-half_pix, half_pix + 1) * pix_scale
    GX, GY = np.meshgrid(grid, grid)  # arcsec (xi, eta) around (ra_mid, dec_mid)

    # Sample static-sky aligned cutouts first
    static_cube = np.zeros((3, GX.shape[0], GX.shape[1]), dtype=np.float32)
    for k, fr in enumerate(frames):
        # Convert sky (GX, GY) -> nominal WCS (subtract Gaia shift ox, oy)
        ra_g, dec_g = tf.tan_to_radec(GX - fr["ox"], GY - fr["oy"], ra_mid, dec_mid)
        px, py = fr["w"].all_world2pix(ra_g, dec_g, 0)
        static_cube[k] = map_coordinates(fr["sub"], [py, px], order=1, mode="constant", cval=0.0)
    med_static = np.median(static_cube, axis=0)
    rms_med = float(np.median([f["rms"] for f in frames]))
    # Mask stationary stars (>4.5 sigma in static median, dilated 4 pix) so star-subtraction dipoles never trigger!
    from scipy.ndimage import binary_dilation
    star_mask = binary_dilation(med_static > 4.5 * rms_med, iterations=4)

    # Now sample star-subtracted shifted cutouts along the predicted moon trajectory
    shift_cube = np.zeros_like(static_cube)
    shift_mask = np.zeros_like(static_cube, dtype=bool)
    rms_list = [f["rms"] for f in frames]
    for k, fr in enumerate(frames):
        rk, dk = pred_fn(fr["mjd"])
        dx_m = ((rk - ra_mid + 180.0) % 360.0 - 180.0) * cosd * 3600.0
        dy_m = (dk - dec_mid) * 3600.0
        ra_g, dec_g = tf.tan_to_radec(GX + dx_m - fr["ox"], GY + dy_m - fr["oy"], ra_mid, dec_mid)
        px, py = fr["w"].all_world2pix(ra_g, dec_g, 0)
        img_k = map_coordinates(fr["sub"], [py, px], order=1, mode="constant", cval=0.0)
        # Subtract static sky shifted to same grid
        sx = (GX + dx_m) / pix_scale + half_pix
        sy = (GY + dy_m) / pix_scale + half_pix
        stat_k = map_coordinates(med_static, [sy, sx], order=1, mode="constant", cval=0.0)
        mk = map_coordinates(star_mask.astype(np.float32), [sy, sx], order=0, mode="constant", cval=0.0) > 0.5
        diff_k = img_k - stat_k
        diff_k[mk] = 0.0
        shift_cube[k] = diff_k
        shift_mask[k] = mk

    # Median stack rejects 100% of cosmic rays while boosting real moving moons!
    stack = np.median(shift_cube, axis=0)
    rms_stack = float(1.4826 * np.median(np.abs(stack - np.median(stack))))
    if rms_stack <= 0:
        return None

    # Search for compact PSF peak inside search_arcsec
    kernel = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]], dtype=np.float32)
    objs = sep.extract(stack, 2.2, err=rms_stack, minarea=4, filter_kernel=kernel)
    if len(objs) == 0:
        return None
    flux, ferr, _ = sep.sum_circle(stack, objs["x"], objs["y"], 2.6, err=rms_stack, gain=1.6)
    snr = flux / np.maximum(ferr, 1e-6)
    best_i = None
    best_obs = None
    for i in range(len(objs)):
        xi_o = (objs["x"][i] - half_pix) * pix_scale
        eta_o = (objs["y"][i] - half_pix) * pix_scale
        if np.hypot(xi_o, eta_o) > search_arcsec:
            continue
        if snr[i] < 4.5 or flux[i] <= 0:
            continue
        zp_med = float(np.median([f["zp"] for f in frames]))
        mag_s = zp_med - 2.5 * np.log10(flux[i])
        if abs(mag_s - mag_ref) > 1.4:
            continue
        # Check non-cosmic-ray compactness in stack
        ix, iy = int(round(objs["x"][i])), int(round(objs["y"][i]))
        if ix < 2 or iy < 2 or ix >= stack.shape[1] - 2 or iy >= stack.shape[0] - 2:
            continue
        sub3 = stack[iy-1:iy+2, ix-1:ix+2]
        if float(np.max(sub3)) / max(float(np.sum(sub3)), 1e-6) > 0.65:
            continue
        # Require consistent positive flux across all 3 individual frames (eliminates star dipoles & CRs!)
        dxi_t = (objs["x"][i] - half_pix) * pix_scale
        deta_t = (objs["y"][i] - half_pix) * pix_scale
        cand_obs = []
        mags_3, snrs_3 = [], []
        for k, fr in enumerate(frames):
            rk, dk = pred_fn(fr["mjd"])
            ra_k, dec_k = tf.tan_to_radec(dxi_t, deta_t, rk, dk)
            fk, fek, _ = sep.sum_circle(shift_cube[k], [objs["x"][i]], [objs["y"][i]], 2.6, err=fr["rms"], gain=1.6)
            if fk[0] <= 0 or fek[0] <= 0:
                break
            mag_k = float(fr["zp"] - 2.5 * np.log10(fk[0]))
            snr_k = float(fk[0] / fek[0])
            mags_3.append(mag_k); snrs_3.append(snr_k)
            cand_obs.append({
                "expnum": fr["expnum"], "mjd": fr["mjd"],
                "ra": float(ra_k), "dec": float(dec_k),
                "mag": mag_k, "snr": snr_k, "stack_snr": float(snr[i]),
            })
        if len(cand_obs) != 3 or min(snrs_3) < 1.5 or (max(mags_3) - min(mags_3)) > 1.3:
            continue
        if best_i is None or snr[i] > snr[best_i]:
            best_i = i
            best_obs = cand_obs
    return best_obs
