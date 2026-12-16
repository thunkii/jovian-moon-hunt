import os, json, time, warnings
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
import sep

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"

# Riello et al. (2021) Gaia EDR3/DR3 -> Johnson-Cousins R_C transformation
# G - R_C = -0.02275 + 0.3961*c - 0.1243*c^2 - 0.01396*c^3 + 0.003775*c^4 (valid -0.5 < BP-RP < 2.75)
def gaia_to_Rc(g, bp, rp):
    c = np.clip(bp - rp, -0.5, 2.75)
    g_minus_R = -0.02275 + 0.3961*c - 0.1243*c**2 - 0.01396*c**3 + 0.003775*c**4
    return g - g_minus_R

def load_gaia_catalog(epoch_yr=2003.15):
    data = np.genfromtxt(f"{PROJ}/gaia_dr3_jup2003.csv", delimiter=",", names=True)
    ra = data["ra"].copy()
    dec = data["dec"].copy()
    pmra = np.where(np.isfinite(data["pmra"]), data["pmra"], 0.0)
    pmdec = np.where(np.isfinite(data["pmdec"]), data["pmdec"], 0.0)
    g = data["phot_g_mean_mag"]
    rp = data["phot_rp_mean_mag"]
    bp = data["phot_bp_mean_mag"]
    # Propagate proper motion from Gaia DR3 epoch (2016.0) to epoch_yr
    dt = epoch_yr - 2016.0
    ra_ep = ra + (pmra / 3.6e6) * dt / np.cos(np.deg2rad(dec))
    dec_ep = dec + (pmdec / 3.6e6) * dt
    # Compute Rc magnitude
    valid_c = np.isfinite(bp) & np.isfinite(rp) & ((bp - rp) > -0.5) & ((bp - rp) < 2.75)
    rc = np.where(valid_c, gaia_to_Rc(g, np.where(valid_c, bp, 0.8), np.where(valid_c, rp, 0.0)), g - 0.25)
    return {"ra": ra_ep, "dec": dec_ep, "rc": rc, "g": g}

def radec_to_tan(ra, dec, ra0, dec0):
    """Project (ra, dec) [deg] to gnomonic tangent plane (xi, eta) [arcsec] around (ra0, dec0)."""
    r = np.deg2rad(ra); d = np.deg2rad(dec)
    r0 = np.deg2rad(ra0); d0 = np.deg2rad(dec0)
    cosd = np.cos(d); sind = np.sin(d)
    cosd0 = np.cos(d0); sind0 = np.sin(d0)
    dr = r - r0
    denom = sind * sind0 + cosd * cosd0 * np.cos(dr)
    xi = (cosd * np.sin(dr)) / denom
    eta = (sind * cosd0 - cosd * sind0 * np.cos(dr)) / denom
    return np.rad2deg(xi) * 3600.0, np.rad2deg(eta) * 3600.0

def tan_to_radec(xi_arcsec, eta_arcsec, ra0, dec0):
    """Inverse gnomonic projection from (xi, eta) [arcsec] to (ra, dec) [deg]."""
    xi = np.deg2rad(xi_arcsec / 3600.0)
    eta = np.deg2rad(eta_arcsec / 3600.0)
    r0 = np.deg2rad(ra0); d0 = np.deg2rad(dec0)
    rho = np.hypot(xi, eta)
    c = np.arctan(rho)
    sin_c = np.sin(c); cos_c = np.cos(c)
    with np.errstate(divide="ignore", invalid="ignore"):
        dec = np.arcsin(np.where(rho == 0, np.sin(d0), cos_c * np.sin(d0) + eta * sin_c * np.cos(d0) / rho))
        ra = r0 + np.arctan2(xi * sin_c, rho * np.cos(d0) * cos_c - eta * np.sin(d0) * sin_c)
    return np.rad2deg(ra) % 360.0, np.rad2deg(dec)

def fit_poly_wcs(x, y, xi_ref, eta_ref, order=2):
    """Fit 2D polynomial mapping normalized (x,y) -> (xi, eta) with sigma clipping."""
    u = (x - 1024.0) / 1024.0
    v = (y - 2306.0) / 2306.0
    def design(uu, vv):
        if order == 2:
            return np.column_stack([np.ones_like(uu), uu, vv, uu**2, uu*vv, vv**2])
        return np.column_stack([np.ones_like(uu), uu, vv])
    A = design(u, v)
    mask = np.ones(len(x), dtype=bool)
    for _ in range(4):
        if np.sum(mask) < 8:
            break
        cx, _, _, _ = np.linalg.lstsq(A[mask], xi_ref[mask], rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A[mask], eta_ref[mask], rcond=None)
        rx = xi_ref - A @ cx
        ry = eta_ref - A @ cy
        r = np.hypot(rx, ry)
        med = np.median(r[mask])
        sig = max(0.05, 1.4826 * med)
        new_mask = r < max(0.25, 3.0 * sig)
        if np.sum(new_mask) < 8:
            break
        mask = new_mask
    rms = np.sqrt(np.mean(r[mask]**2))
    return cx, cy, rms, int(np.sum(mask)), mask

def eval_poly_wcs(x, y, cx, cy):
    u = (x - 1024.0) / 1024.0
    v = (y - 2306.0) / 2306.0
    if len(cx) == 6:
        A = np.column_stack([np.ones_like(u), u, v, u**2, u*v, v**2])
    else:
        A = np.column_stack([np.ones_like(u), u, v])
    return A @ cx, A @ cy

def _process_single_ccd(args):
    fits_path, ext, gaia_ra, gaia_dec, gaia_rc = args
    sep.set_extract_pixstack(2000000)
    with fits.open(fits_path, memmap=False) as hdul:
        h = hdul[ext].header
        raw = hdul[ext].data
        # Trim to DATASEC [33:2080, 1:4612] -> 0-based [0:4612, 32:2080]
        x0_trim, y0_trim = 32, 0
        ny_max = min(4612, raw.shape[0])
        nx_max = min(2080, raw.shape[1])
        data = np.ascontiguousarray(raw[y0_trim:ny_max, x0_trim:nx_max], dtype=np.float32)
        w = WCS(h)
        mjd = float(h.get("MJDATE", hdul[0].header.get("MJDATE", 0.0)))
        exptime = float(h.get("EXPTIME", hdul[0].header.get("EXPTIME", 140.0)))
    
    ny, nx = data.shape
    mask = (~np.isfinite(data)) | (data <= 1.0) | (data >= 55000.0)
    bkg = sep.Background(data, mask=mask, bw=64, bh=64, fw=3, fh=3)
    sub = data - bkg
    rms_map = bkg.rms()
    rms_sky = bkg.globalrms
    if rms_sky <= 0 or not np.isfinite(rms_sky):
        return None
    
    # Optimal Gaussian matched-filter extraction using 2D local RMS map (crucial near Jupiter's scattered light!)
    kernel = np.array([[1.0, 2.0, 1.0], [2.0, 4.0, 2.0], [1.0, 2.0, 1.0]], dtype=np.float32)
    objs = sep.extract(sub, 1.75, err=rms_map, mask=mask, minarea=3, filter_kernel=kernel, deblend_nthresh=16, deblend_cont=0.05)
    if len(objs) < 10:
        return None
    
    x = objs["x"]
    y = objs["y"]
    a_ax = objs["a"]; b_ax = objs["b"]
    # Fast pre-filter before winpos so we don't waste CPU on edges/hot pixels
    pre = (
        (x > 10) & (x < nx - 10) & (y > 10) & (y < ny - 10) &
        (b_ax >= 0.55) & (a_ax / np.maximum(b_ax, 0.1) < 3.2) &
        (objs["peak"] < 52000.0)
    )
    if np.sum(pre) < 10:
        return None
    x = x[pre]; y = y[pre]; a_ax = a_ax[pre]; b_ax = b_ax[pre]; peak = objs["peak"][pre]
    
    # Optimal PSF aperture photometry (r=2.6 pix ~ 0.67*FWHM for 0.75" seeing) with 2D local RMS map!
    flux_opt, ferr_opt, flg_opt = sep.sum_circle(sub, x, y, 2.6, err=rms_map, mask=mask, gain=1.6)
    snr_opt = np.where(ferr_opt > 0, flux_opt / ferr_opt, 0.0)
    keep = (snr_opt >= 2.5) & (flux_opt > 0)
    if np.sum(keep) < 10:
        return None
    x = x[keep]; y = y[keep]; a_ax = a_ax[keep]; b_ax = b_ax[keep]; peak = peak[keep]
    
    # Windowed centroiding ONLY on surviving SNR>=2.8 sources!
    sig_win = np.clip(1.3 * np.sqrt(np.maximum(a_ax * b_ax, 0.4)), 0.9, 3.5)
    xw, yw, flag_w = sep.winpos(sub, x, y, sig_win)
    good_w = (flag_w == 0) & np.isfinite(xw) & np.isfinite(yw) & (np.hypot(xw - x, yw - y) < 2.0)
    xc = np.where(good_w, xw, x)
    yc = np.where(good_w, yw, y)
    
    flux4, ferr4, flg4 = sep.sum_circle(sub, xc, yc, 2.6, err=rms_map, mask=mask, gain=1.6)
    flux8, ferr8, flg8 = sep.sum_circle(sub, xc, yc, 7.0, err=rms_map, mask=mask, gain=1.6)
    snr4 = np.where(ferr4 > 0, flux4 / ferr4, 0.0)
    keep2 = (snr4 >= 2.5) & (flux4 > 0)
    if np.sum(keep2) < 10:
        return None
    xc = xc[keep2]; yc = yc[keep2]
    flux4 = flux4[keep2]; ferr4 = ferr4[keep2]; snr4 = snr4[keep2]
    flux8 = flux8[keep2]; flg8 = flg8[keep2]
    peak = peak[keep2]; a_ax = a_ax[keep2]; b_ax = b_ax[keep2]
    
    # Initial nominal RA/Dec using raw pixel coords (xc + x0_trim, yc + y0_trim)
    ra0, dec0 = w.all_pix2world(xc + x0_trim, yc + y0_trim, 0)
    ra_c, dec_c = w.all_pix2world(nx/2.0 + x0_trim, ny/2.0 + y0_trim, 0)
    ra_c, dec_c = float(ra_c), float(dec_c)
    
    # Select nearby Gaia stars within 0.28 deg of CCD center
    cosd = np.cos(np.deg2rad(dec_c))
    gmask = (np.abs(gaia_ra - ra_c) * cosd < 0.25) & (np.abs(gaia_dec - dec_c) < 0.25)
    if np.sum(gmask) < 10:
        return None
    gra = gaia_ra[gmask]; gdec = gaia_dec[gmask]; grc = gaia_rc[gmask]
    
    # Project both to tangent plane around CCD center
    xi_det, eta_det = radec_to_tan(ra0, dec0, ra_c, dec_c)
    xi_gaia, eta_gaia = radec_to_tan(gra, gdec, ra_c, dec_c)
    
    # Coarse offset estimation using bright unsaturated stars (SNR > 25, peak < 40000)
    bright = (snr4 > 25) & (peak < 40000) & (flux8 > 0)
    if np.sum(bright) < 8:
        bright = snr4 > 12
    idx_b = np.where(bright)[0]
    # Find dominant (dxi, deta) shift within +/- 90 arcsec
    dxi_all, deta_all = [], []
    tree_g = cKDTree(np.column_stack([xi_gaia, eta_gaia]))
    for ib in idx_b:
        nbrs = tree_g.query_ball_point([xi_det[ib], eta_det[ib]], 90.0)
        for j in nbrs:
            dxi_all.append(xi_gaia[j] - xi_det[ib])
            deta_all.append(eta_gaia[j] - eta_det[ib])
    if len(dxi_all) < 8:
        return None
    dxi_all = np.array(dxi_all); deta_all = np.array(deta_all)
    # 2D histogram with 4" bins to find peak offset
    H, xedges, yedges = np.histogram2d(dxi_all, deta_all, bins=45, range=[[-90, 90], [-90, 90]])
    ix_m, iy_m = np.unravel_index(np.argmax(H), H.shape)
    off_x = 0.5 * (xedges[ix_m] + xedges[ix_m + 1])
    off_y = 0.5 * (yedges[iy_m] + yedges[iy_m + 1])
    # Refine offset with finer median within 6"
    near = (np.abs(dxi_all - off_x) < 6.0) & (np.abs(deta_all - off_y) < 6.0)
    if np.sum(near) >= 6:
        off_x = np.median(dxi_all[near])
        off_y = np.median(deta_all[near])
    
    # Match bright stars to Gaia within 3.5" after applying coarse offset
    dist_g, ind_g = tree_g.query(np.column_stack([xi_det[idx_b] + off_x, eta_det[idx_b] + off_y]))
    m_ok = dist_g < 3.5
    if np.sum(m_ok) < 8:
        return None
    xm = xc[idx_b[m_ok]]; ym = yc[idx_b[m_ok]]
    xig_m = xi_gaia[ind_g[m_ok]]; etag_m = eta_gaia[ind_g[m_ok]]
    rc_m = grc[ind_g[m_ok]]
    f8_m = flux8[idx_b[m_ok]]; f4_m = flux4[idx_b[m_ok]]
    
    order = 2 if np.sum(m_ok) >= 15 else 1
    cx, cy, wcs_rms, n_wcs, wcs_mask = fit_poly_wcs(xm, ym, xig_m, etag_m, order=order)
    
    # Apply fitted WCS to all detections
    xi_cal, eta_cal = eval_poly_wcs(xc, yc, cx, cy)
    ra_cal, dec_cal = tan_to_radec(xi_cal, eta_cal, ra_c, dec_c)
    
    # Photometric zeropoint for r=4.5 aperture directly against Gaia Rc
    zp_samples = rc_m[wcs_mask] + 2.5 * np.log10(np.maximum(f4_m[wcs_mask], 1.0))
    zp_med = float(np.median(zp_samples))
    zp_sig = float(1.4826 * np.median(np.abs(zp_samples - zp_med)))
    good_zp = np.abs(zp_samples - zp_med) < max(0.15, 3.0 * zp_sig)
    if np.sum(good_zp) >= 5:
        zp_med = float(np.median(zp_samples[good_zp]))
    
    mag_rc = zp_med - 2.5 * np.log10(flux4)
    mag_err = 1.0857 / snr4
    # 5-sigma limiting magnitude in r=2.6 aperture
    flux_5sig = 5.0 * rms_sky * np.sqrt(np.pi * 2.6**2)
    lim_mag = zp_med - 2.5 * np.log10(flux_5sig)
    
    return {
        "ext": ext,
        "mjd": mjd,
        "exptime": exptime,
        "wcs_rms": float(wcs_rms),
        "n_wcs": n_wcs,
        "zp": zp_med,
        "lim_mag": float(lim_mag),
        "ra": ra_cal,
        "dec": dec_cal,
        "x": xc,
        "y": yc,
        "mag": mag_rc,
        "mag_err": mag_err,
        "snr": snr4,
        "fwhm": 2.355 * np.sqrt(a_ax * b_ax) * 0.187,
        "elong": a_ax / np.maximum(b_ax, 0.1),
    }

def extract_exposure(fits_path, gaia, max_workers=8):
    with fits.open(fits_path, memmap=False) as hdul:
        n_ext = len(hdul) - 1
        ph = hdul[0].header
        mjd = float(ph.get("MJDATE", 0.0))
        exptime = float(ph.get("EXPTIME", 140.0))
        obj = str(ph.get("OBJECT", ""))
        expnum = int(ph.get("EXPNUM", 0))
    args = [(fits_path, ext, gaia["ra"], gaia["dec"], gaia["rc"]) for ext in range(1, n_ext + 1)]
    ccds = []
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_process_single_ccd, args):
            if res is not None:
                ccds.append(res)
    if not ccds:
        return None
    # Concatenate all CCD catalogs
    out = {
        "expnum": expnum,
        "object": obj,
        "mjd": mjd + 0.5 * exptime / 86400.0,  # mid-exposure MJD!
        "exptime": exptime,
        "n_ccds": len(ccds),
        "med_wcs_rms": float(np.median([c["wcs_rms"] for c in ccds])),
        "med_lim_mag": float(np.median([c["lim_mag"] for c in ccds])),
        "ra": np.concatenate([c["ra"] for c in ccds]),
        "dec": np.concatenate([c["dec"] for c in ccds]),
        "x": np.concatenate([c["x"] for c in ccds]),
        "y": np.concatenate([c["y"] for c in ccds]),
        "ext": np.concatenate([np.full(len(c["ra"]), c["ext"], dtype=np.int16) for c in ccds]),
        "mag": np.concatenate([c["mag"] for c in ccds]),
        "mag_err": np.concatenate([c["mag_err"] for c in ccds]),
        "snr": np.concatenate([c["snr"] for c in ccds]),
        "fwhm": np.concatenate([c["fwhm"] for c in ccds]),
        "elong": np.concatenate([c["elong"] for c in ccds]),
    }
    return out

if __name__ == "__main__":
    t0 = time.time()
    gaia = load_gaia_catalog(2003.15)
    print(f"Loaded {len(gaia['ra'])} Gaia DR3 stars in {time.time()-t0:.2f}s")
    t1 = time.time()
    cat = extract_exposure(f"{PROJ}/tmp/691363p.fits.fz", gaia, max_workers=8)
    print(f"Extracted 691363p in {time.time()-t1:.2f}s: {len(cat['ra'])} sources, {cat['n_ccds']}/36 CCDs calibrated, median WCS RMS = {cat['med_wcs_rms']:.4f}\", 5-sigma depth Rc = {cat['med_lim_mag']:.2f}")
