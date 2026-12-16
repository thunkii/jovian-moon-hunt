import os, json, time, subprocess, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
import sep
import triplet_finder as tf
import jup_orbit as jo

warnings.filterwarnings("ignore")
PROJ = tf.PROJ
SODA_DIR = f"{PROJ}/soda_tmp"
os.makedirs(SODA_DIR, exist_ok=True)

def fetch_soda_cutout(pid, ra_deg, dec_deg, radius_deg=0.025, out_path=None):
    if out_path is None:
        out_path = f"{SODA_DIR}/{pid}_{ra_deg:.4f}_{dec_deg:.4f}.fits"
    if os.path.exists(out_path) and os.path.getsize(out_path) > 5000:
        return out_path
    url = f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?ID=cadc:CFHT/{pid}.fits.fz&CIRCLE={ra_deg:.6f}+{dec_deg:.6f}+{radius_deg:.4f}"
    cmd = ["curl", "-sL", "--http1.1", "--fail", "--max-time", "45", url, "-o", out_path]
    res = subprocess.run(cmd)
    if res.returncode == 0 and os.path.exists(out_path) and os.path.getsize(out_path) > 5000:
        try:
            with fits.open(out_path, memmap=False) as h:
                if len(h) >= 1:
                    return out_path
        except Exception:
            pass
    if os.path.exists(out_path):
        os.remove(out_path)
    return None

def measure_cutout(fits_path, ra_pred_fn, dec_pred_fn, gaia, search_arcsec=30.0):
    """Calibrate ALL image HDUs in a CADC SODA cutout against Gaia DR3 and return sources near predicted (ra, dec) at the exposure's exact MJD."""
    sep.set_extract_pixstack(1000000)
    out = []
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
            if ny < 40 or nx < 40:
                continue
            h = img_hdu.header
            mjd = float(h.get("MJDATE", mjd0))
            mjd_mid = mjd + 0.5 * exptime / 86400.0
            ra_pred = ra_pred_fn(mjd_mid) if callable(ra_pred_fn) else float(ra_pred_fn)
            dec_pred = dec_pred_fn(mjd_mid) if callable(dec_pred_fn) else float(dec_pred_fn)
            w = WCS(h)
            mask = (~np.isfinite(data)) | (data <= 1.0) | (data >= 55000.0)
            bkg = sep.Background(data, mask=mask, bw=min(64, ny//2), bh=min(64, nx//2), fw=3, fh=3)
            sub = data - bkg
            rms_sky = bkg.globalrms
            if rms_sky <= 0 or not np.isfinite(rms_sky):
                continue
            kernel = np.array([[1.0, 2.0, 1.0], [2.0, 4.0, 2.0], [1.0, 2.0, 1.0]], dtype=np.float32)
            objs = sep.extract(sub, 1.35, err=rms_sky, mask=mask, minarea=3, filter_kernel=kernel)
            if len(objs) < 2:
                continue
            x = objs["x"]; y = objs["y"]
            sig_win = np.clip(1.3 * np.sqrt(np.maximum(objs["a"]*objs["b"], 0.4)), 0.9, 3.5)
            xw, yw, fw = sep.winpos(sub, x, y, sig_win)
            okw = (fw == 0) & np.isfinite(xw) & np.isfinite(yw) & (np.hypot(xw-x, yw-y) < 2.0)
            xc = np.where(okw, xw, x); yc = np.where(okw, yw, y)
            flux, ferr, _ = sep.sum_circle(sub, xc, yc, 2.6, err=rms_sky, mask=mask, gain=1.6)
            snr = np.where(ferr > 0, flux / ferr, 0.0)

            ra0, dec0 = w.all_pix2world(xc, yc, 0)
            xi_d, eta_d = tf.radec_to_tan(ra0, dec0, ra_pred, dec_pred)

            cosd = np.cos(np.deg2rad(dec_pred))
            gm = (np.abs(gaia["ra"] - ra_pred)*cosd < 0.08) & (np.abs(gaia["dec"] - dec_pred) < 0.08)
            if np.sum(gm) < 2:
                continue
            xig, etag = tf.radec_to_tan(gaia["ra"][gm], gaia["dec"][gm], ra_pred, dec_pred)
            grc = gaia["rc"][gm]

            bright = (snr > 8) & (objs["peak"] < 45000)
            if np.sum(bright) < 3:
                bright = snr > 4
            ib = np.where(bright)[0]
            tree_g = cKDTree(np.column_stack([xig, etag]))
            dxs, dys = [], []
            for i in ib:
                for j in tree_g.query_ball_point([xi_d[i], eta_d[i]], 60.0):
                    dxs.append(xig[j] - xi_d[i]); dys.append(etag[j] - eta_d[i])
            if len(dxs) < 2:
                continue
            dxs = np.array(dxs); dys = np.array(dys)
            best_n, ox, oy = 0, 0.0, 0.0
            for kk in range(len(dxs)):
                mm = (np.abs(dxs - dxs[kk]) < 2.5) & (np.abs(dys - dys[kk]) < 2.5)
                cnt = int(np.sum(mm))
                if cnt > best_n:
                    best_n = cnt
                    ox, oy = float(np.median(dxs[mm])), float(np.median(dys[mm]))
            if best_n < 2:
                continue

            dist_g, ind_g = tree_g.query(np.column_stack([xi_d[ib]+ox, eta_d[ib]+oy]))
            mok = dist_g < 2.0
            if np.sum(mok) >= 2:
                ox = float(np.median(xig[ind_g[mok]] - xi_d[ib[mok]]))
                oy = float(np.median(etag[ind_g[mok]] - eta_d[ib[mok]]))
                zp = float(np.median(grc[ind_g[mok]] + 2.5*np.log10(np.maximum(flux[ib[mok]], 1.0))))
            else:
                continue

            xi_c = xi_d + ox; eta_c = eta_d + oy
            ra_c, dec_c = tf.tan_to_radec(xi_c, eta_c, ra_pred, dec_pred)
            d_pred = np.hypot(xi_c, eta_c)
            sel = (d_pred < search_arcsec) & (snr >= 2.5) & (flux > 0)
            for i in np.where(sel)[0]:
                out.append({
                    "expnum": expnum,
                    "mjd": mjd_mid,
                    "ra": float(ra_c[i]), "dec": float(dec_c[i]),
                    "mag": float(zp - 2.5*np.log10(flux[i])),
                    "snr": float(snr[i]),
                    "d_pred": float(d_pred[i]),
                })
    return out
