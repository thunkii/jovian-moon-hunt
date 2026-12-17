"""Re-measure the reviewed February 2003 CFHT extensions from SODA pixels.

The review fixes which fields to revisit and which candidate in each to keep.
The search locus, rate and measurements still come from Subaru and the images.
See legacy step5d/5e, step6 and run2_cfht_soda_recover for the two passes.
"""
import os
import tempfile
import urllib.request
import warnings
from pathlib import Path
from typing import NamedTuple

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from scipy.interpolate import CubicSpline
from scipy.ndimage import binary_dilation, convolve, map_coordinates, shift as image_shift
from scipy.spatial import cKDTree

from .config import DATA_DIR, EPHEMERIS_DIR
from .dynamics import GM_JUP, JupDynamics
from .imaging import KERNEL_3x3, SSL_CTX, radec_to_tan

SCALE = 0.187  # arcsec / resampled pixel


class Triplet(NamedTuple):
    mjd: float  # mean exposure start time (not the midpoint used for stacking)
    products: tuple[str, str, str]
    circle: tuple[float, float, float]  # SODA request in degrees
    rank: int = 1  # 1-based among clean 3/3 candidates in descending stack S/N
    refit: bool = False


# Original SODA windows: fan centre and width (step5d, Run 2), except for the
# second field of S03B001, targeted from the fit including the first triplet.
# Keep even the original decimal precision: a different crop changes SEP sky.
SHEPPARD_2 = ("691382p", "691386p", "691392p")
REVIEW = {
    "S03B001": [
        Triplet(52694.4237443, ("691365p", "691371p", "691377p"), (134.921159, 18.605912, .0408)),
        Triplet(52694.463026699996, SHEPPARD_2, (134.940621, 18.603190, .0181), refit=True),
    ],
    "S03B002": [Triplet(52694.463026699996, SHEPPARD_2, (134.575601, 18.583256, .0486), rank=3)],
    "S03B003": [
        Triplet(52695.50874486667, ("691644p", "691650p", "691656p"), (133.991949, 19.085657, .0486), rank=3),
    ],
    "S03B007": [
        Triplet(52694.42136286667, ("691364p", "691370p", "691376p"), (134.819037, 17.457163, .0379)),
        Triplet(52694.46931436667, ("691384p", "691390p", "691394p"), (134.813228, 17.458825, .0381)),
    ],
}


def _cutout(directory, product, circle):
    """Use the original CADC file ID and cache names for these fixed requests."""
    ra, dec, radius = circle
    path = directory / f"{product}_{ra:.4f}_{dec:.4f}.fits"
    if path.is_file():
        return path
    directory.mkdir(parents=True, exist_ok=True)
    url = ("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?"
           f"ID=cadc:CFHT/{product}.fits.fz&CIRCLE={ra:.6f}+{dec:.6f}+{radius:.4f}")
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        stage = Path(tmp) / path.name
        with urllib.request.urlopen(url, context=SSL_CTX, timeout=120) as response:
            stage.write_bytes(response.read())
        with fits.open(stage, memmap=False) as hdus:
            if hdus[0].header.get("EXPNUM") != int(product[:-1]):
                raise ValueError(f"Wrong CFHT product at {url}")
            if not any(hdu.data is not None and hdu.data.ndim == 2 for hdu in hdus):
                raise ValueError(f"No CFHT image at {url}")
        os.replace(stage, path)
    return path


class _SurveyDynamics(JupDynamics):
    def obs_ssb_pos(self, mjd_utc, stn="568"):
        # Reproduce the 2003 search's UTC -> TDB approximation. Even microsecond
        # changes in a short Subaru baseline can toggle masked stack pixels.
        pos, jd = super().obs_ssb_pos(mjd_utc, stn)
        tt = mjd_utc + 2400000.5 + 64.184 / 86400
        g = np.deg2rad(357.53 + 0.98560028 * (tt - 2451545.0))
        tdb = tt + 0.001657 * np.sin(g) / 86400
        return pos + (self.sp_ear(tdb) - self.sp_ear(jd)), tdb


def _survey_dynamics():
    dyn = _SurveyDynamics(legacy_survey=True)
    # The short-arc search used the same Maunakea approximation for both
    # instruments, and two-day (not five-day) Horizons 599 ICRF SSB positions.
    dyn.obscodes["568"] = dict(lon_deg=204.5278, rcos=0.94101, rsin=0.33754)
    vectors = np.loadtxt(EPHEMERIS_DIR / "cfht_jupiter.csv", delimiter=",", skiprows=1)
    dyn.sp_jup = CubicSpline(vectors[:, 0], vectors[:, 1:], extrapolate=False)
    return dyn


def _position_rate(dyn, orbit, mjd):
    ra, dec, _ = dyn.predict_radec(orbit, mjd)
    ra2, dec2, _ = dyn.predict_radec(orbit, mjd + 0.5 / 24)
    return ra, dec, (ra2 - ra) * np.cos(np.deg2rad(dec)) * 7200, (dec2 - dec) * 7200


def _fan(dyn, obs, mjd):
    """Propagate bound endpoint solutions on the historical (z, vz) grid."""
    prep = dyn.prep_obs(obs)
    t0, t1 = prep["t_tdb"][[0, -1]]
    dt = t1 - t0
    r = prep["r_obs"][[0, -1]]
    j = dyn.sp_jup([t0, t1])
    dist = np.linalg.norm(j - r, axis=1)
    ua, ub = prep["u_vec"][[0, -1]]
    end = dyn.obs_ssb_pos(mjd)[1] + 0.5
    points = []
    for z in np.linspace(-0.22, 0.22, 13):
        a = r[0] + (dist[0] + z) * ua - j[0]
        radius = np.linalg.norm(a)
        if radius > 0.36:
            continue
        for vz in np.linspace(-0.0022, 0.0022, 5):
            b = r[1] + (dist[1] + z + vz * dt) * ub - j[1]
            v = (b - a) / dt - 0.5 * dyn.accel(t0, a) * dt
            if 0.5 * np.dot(v, v) >= GM_JUP / radius:
                continue
            orbit = dyn.propagate(t0, np.r_[a, v], t0 - 0.5, end, rtol=1e-7, atol=1e-9)
            points.append(_position_rate(dyn, orbit, mjd))
    if not points:
        raise ValueError("No bound orbits in the Subaru endpoint grid")
    return np.array(points)


def _gaia():
    """Gaia DR3 G < 18.8 field subset, moved from epoch 2016.0 to 2003.15."""
    g = np.genfromtxt(DATA_DIR / "survey" / "cfht_gaia_dr3.csv", names=True, delimiter=",")
    years = 2003.15 - 2016.0
    ra = g["ra"] + np.nan_to_num(g["pmra"]) / 3.6e6 * years / np.cos(np.deg2rad(g["dec"]))
    dec = g["dec"] + np.nan_to_num(g["pmdec"]) / 3.6e6 * years
    # Gaia G to approximate Cousins R (same colour cut and fallback as survey).
    c = g["phot_bp_mean_mag"] - g["phot_rp_mean_mag"]
    correction = -0.02275 + 0.3961*c - 0.1243*c**2 - 0.01396*c**3 + 0.003775*c**4
    rc = g["phot_g_mean_mag"] - np.where((c > -0.5) & (c < 2.75), correction, 0.25)
    return ra, dec, rc


def _lock(sub, rms, mask, wcs, center, gaia):
    """Find the densest 5 arcsec box of Gaia-source differences; refine within 2"."""
    stars = sep.extract(sub, 2, err=rms, mask=mask, minarea=3, filter_kernel=KERNEL_3x3)
    if len(stars) < 3:
        return None
    flux, err, _ = sep.sum_circle(sub, stars["x"], stars["y"], 2.6, err=rms, mask=mask, gain=1.6)
    snr = flux / np.maximum(err, 1e-6)
    use = (snr > 8) & (stars["peak"] < 45000)
    if use.sum() < 2:
        use = snr > 4
    coords = wcs.all_pix2world(stars["x"][use], stars["y"][use], 0)
    sources = np.column_stack(radec_to_tan(*coords, *center))
    ra, dec, rc = gaia
    near = (np.abs(ra - center[0]) * np.cos(np.deg2rad(center[1])) < 0.06) & (np.abs(dec - center[1]) < 0.06)
    refs = np.column_stack(radec_to_tan(ra[near], dec[near], *center))
    tree = cKDTree(refs)
    offsets = np.array([refs[k] - s for s in sources for k in tree.query_ball_point(s, 60)])
    if len(offsets) < 2:
        return None
    groups = cKDTree(offsets).query_ball_point(offsets, 2.5, p=np.inf)
    group = max(groups, key=len)
    if len(group) < 2:
        return None
    dist, idx = tree.query(sources + np.median(offsets[group], axis=0))
    good = dist < 2
    if good.sum() < 2:
        return None
    shift = np.median(refs[idx[good]] - sources[good], axis=0)
    zp = np.median(rc[near][idx[good]] + 2.5 * np.log10(np.maximum(flux[use][good], 1)))
    return shift, zp


class Frame(NamedTuple):
    product: str
    mjd: float
    sub: np.ndarray
    rms: float
    wcs: WCS
    shift: np.ndarray
    zp: float


def _calibrate(path, product, center, gaia):
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        if int(header["EXPNUM"]) != int(product[:-1]):
            raise ValueError(f"Wrong exposure in {path}")
        for hdu in hdus:
            if len(hdu.shape) != 2 or min(hdu.shape) < 80:
                continue
            wcs = WCS(hdu.header)
            x, y = wcs.all_world2pix(*center, 0)
            ny, nx = hdu.shape
            if not (15 < x < nx - 15 and 15 < y < ny - 15):
                continue
            data = np.ascontiguousarray(hdu.data, dtype=np.float32)
            mask = ~np.isfinite(data) | (data <= 1) | (data >= 55000)
            bkg = sep.Background(data, mask=mask)
            sub, rms = data - bkg, float(bkg.globalrms)
            if not rms > 0:
                continue
            lock = _lock(sub, rms, mask, wcs, center, gaia)
            if lock is not None:
                start = hdu.header.get("MJDATE", header.get("MJDATE"))
                mjd = float(start) + float(header["EXPTIME"]) / 172800
                return Frame(product, mjd, sub, rms, wcs, *lock)
    raise ValueError(f"Could not calibrate {product} against Gaia DR3: {path}")


def _world(x, y, center):
    """Invert tangent-plane arcseconds. Works on scalars and broadcast grids."""
    xi, eta = np.deg2rad(x / 3600), np.deg2rad(y / 3600)
    d = np.deg2rad(center[1])
    den = np.cos(d) - eta * np.sin(d)
    ra = center[0] + np.rad2deg(np.arctan2(xi, den))
    dec = np.rad2deg(np.arctan2(np.sin(d) + eta * np.cos(d), np.hypot(den, xi)))
    return ra, dec


def _static(frame, axis, center):
    # Block the WCS transform: the largest grids have >3 million pixels.
    out = np.empty((axis.size, axis.size), dtype=np.float32)
    for i in range(0, axis.size, 128):
        sky = _world(axis - frame.shift[0], axis[i:i+128, None] - frame.shift[1], center)
        x, y = frame.wcs.all_world2pix(*sky, 0)
        out[i:i+128] = map_coordinates(frame.sub, [y, x], order=1, cval=np.nan) / frame.rms
    return out


def _stack(static, displacements):
    """Dilate stars on the stationary median, then stack in the moving frame."""
    sky = np.nanmedian(static, axis=0)
    radius = np.hypot(*np.mgrid[-10:11, -10:11])
    mask = binary_dilation(sky > 2.2, structure=radius <= 5)
    mask |= binary_dilation(sky > 8, structure=radius <= 10)
    moving = np.empty_like(static)
    for image, layer, delta in zip(static, moving, displacements):
        # ndimage shift moves features, hence the minus sign (y, x order).
        shift = -delta[::-1] / SCALE
        clean = np.where(mask, 0, np.nan_to_num(image))
        image_shift(clean, shift, order=1, cval=np.nan, output=layer)
        layer[image_shift(mask, shift, order=0, cval=True)] = np.nan
    # Require >0.4 sigma in at least two frames to reject single-frame spikes.
    keep = np.sum(moving > 0.4, axis=0) >= 2
    np.clip(moving, -4, 12, out=moving)
    moving[:, ~keep] = 0
    stack = np.nanmean(moving, axis=0)
    kernel = KERNEL_3x3.astype(float)
    conv = convolve(stack, kernel / np.linalg.norm(kernel))
    values = conv[conv != 0]
    if not values.size:
        raise ValueError("CFHT stack has no valid pixels")
    noise = 1.4826 * np.median(np.abs(values - np.median(values)))
    if not noise > 0:
        raise ValueError("CFHT stack has no measurable noise")
    return conv / noise


def _locus(axis, points, tolerance):
    """Draw a union of search discs, visiting only their bounding boxes."""
    mask = np.zeros((axis.size, axis.size), bool)
    for x, y in points:
        i, k = np.searchsorted(axis, [x - tolerance, y - tolerance])
        j, l = np.searchsorted(axis, [x + tolerance, y + tolerance], side="right")
        mask[k:l, i:j] |= (axis[i:j] - x)**2 + (axis[k:l, None] - y)**2 <= tolerance**2
    return mask


def _measure(frame, center, x, y, min_snr):
    sky = _world(x - frame.shift[0], y - frame.shift[1], center)
    px, py = frame.wcs.all_world2pix(*sky, 0)
    ny, nx = frame.sub.shape
    if not (8 <= px <= nx - 9 and 8 <= py <= ny - 9):
        return None
    xs, ys = np.array([px]), np.array([py])
    flux, err, _ = sep.sum_circle(frame.sub, xs, ys, 2.6, err=frame.rms, gain=1.6)
    snr = float(flux[0] / max(err[0], 1e-6))
    if not snr >= min_snr:
        return None
    # A weak third measurement can use the stack prediction, but two other
    # frames must have independently converged centroids (checked below).
    independent = False
    if snr >= 2:
        xw, yw, flag = sep.winpos(frame.sub, xs, ys, 1.4)
        if not flag[0] and np.hypot(xw[0] - px, yw[0] - py) < 2.2:
            raw = frame.wcs.all_pix2world(xw[0], yw[0], 0)
            x, y = radec_to_tan(*raw, *center) + frame.shift
            independent = True
    ra, dec = _world(x, y, center)
    mag = float(frame.zp - 2.5 * np.log10(max(flux[0], 1)))
    return dict(obs_id=frame.product, stn="T14", mjd=frame.mjd, ra=float(ra), dec=float(dec),
                mag=round(mag, 2), snr=round(snr, 1), indep=independent)


def _search(frames, center, rate, points, half, tolerance, mag, run2, refit):
    times = np.array([f.mjd for f in frames])
    hours = (times - times.mean()) * 24
    offsets = hours[:, None] * rate
    size = int(np.ceil(half / SCALE))
    axis = np.arange(-size, size + 1) * SCALE
    static = np.array([_static(f, axis, center) for f in frames])
    snr = _stack(static, offsets)
    snr[~_locus(axis, points, tolerance)] = 0
    peaks = sep.extract(snr.astype(np.float32), 4.0 if refit else 4.2, minarea=3)
    for peak in sorted(peaks, key=lambda p: -p["peak"]):
        xy = (np.array([peak["x"], peak["y"]]) - size) * SCALE
        dets = []
        for i, (x, y) in enumerate(xy + offsets):
            ix, iy = np.rint(np.array([x, y]) / SCALE + size).astype(int)
            margin = 16 if run2 else 4
            if not (margin <= ix < axis.size - margin and margin <= iy < axis.size - margin):
                break
            blank = [np.nanmean(image[iy-2:iy+3, ix-2:ix+3])
                     for k, image in enumerate(static) if k != i]
            if not np.nanmedian(blank) <= 1.5:
                break
            det = _measure(frames[i], center, x, y, 1.3 if run2 else 1.2)
            if det is None:
                break
            det["stack_snr"] = round(float(peak["peak"]), 1)
            dets.append(det)
        if len(dets) != 3 or sum(d["indep"] for d in dets) < 2:
            continue
        mags = [d["mag"] for d in dets]
        if np.ptp(mags) > (1.2 if refit else 1.15):
            continue
        if abs(np.median(mags) - mag) > (1.1 if refit else 1.05 if run2 else 1.0):
            continue
        if not refit:
            coords = np.array([radec_to_tan(d["ra"], d["dec"], *center) for d in dets])
            design = np.column_stack([np.ones(3), hours])
            model = np.linalg.lstsq(design, coords, rcond=None)[0]
            rms = np.sqrt(np.mean(np.sum((coords - design @ model)**2, axis=1)))
            if rms > 0.35 or np.linalg.norm(model[1] - rate) > 2.8:
                continue
        yield dets


def _recover(dyn, gaia, path, triplet, obs, mag, run2):
    if triplet.refit:
        fit = dyn.fit_single_opp(obs)
        if fit is None or fit["rms_2d"] > 0.25:
            raise ValueError("No consistent Subaru + CFHT orbit to predict the overlapping field")
        orbit = dyn.propagate(fit["t0_jd"], fit["y_fit"], 2452673, 2452700)
        prediction = _position_rate(dyn, orbit, triplet.mjd)
        center, rate = prediction[:2], np.array(prediction[2:])
        points, half, tolerance = [(0, 0)], 28, 8
    else:
        fan = _fan(dyn, obs, triplet.mjd)
        center = (fan[:, :2].min(axis=0) + fan[:, :2].max(axis=0)) / 2
        rate = np.median(fan[:, 2:], axis=0)
        points = np.column_stack(radec_to_tan(fan[:, 0], fan[:, 1], *center))
        span = np.ptp(fan[:, :2], axis=0) * 1800
        width = max(span[0] * np.cos(np.deg2rad(center[1])), span[1])
        half = min(210, max(65, width + 44)) - 8 if run2 else min(175, width + 49) - 10
        tolerance = 22 if run2 else 24
    if np.linalg.norm(radec_to_tan(*center, *triplet.circle[:2])) > 1:
        raise ValueError("Prediction outside the reviewed CFHT pointing; check unrounded Subaru observations")
    frames = [_calibrate(_cutout(path, p, triplet.circle), p, center, gaia) for p in triplet.products]
    if triplet.refit:
        mid = np.mean([f.mjd for f in frames])
        center = dyn.predict_radec(orbit, mid)[:2]
    results = _search(frames, center, rate, points, half, tolerance, mag, run2, triplet.refit)
    for rank, detections in enumerate(results, start=1):
        if rank == triplet.rank:
            return detections
    raise ValueError(f"No clean CFHT candidate of rank {triplet.rank} in {triplet.products}")


def follow_up(wdir: Path, desig: str, obs: list[dict]) -> list[dict]:
    """Replay reviewed pointings from unrounded Subaru data; return only T14 rows."""
    trips = REVIEW[desig]
    dates = [o["mjd"] for o in obs]
    if len(obs) < 3 or not all(52675 <= t < 52677 for t in dates) or not np.ptp(dates):
        raise ValueError("Expected a February 5–6 Subaru tracklet with distinct epochs")
    dyn, gaia = _survey_dynamics(), _gaia()
    mag = np.median([o["mag"] for o in obs])
    extra = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        # Expected beyond detector edges and under the dilated masks.
        warnings.filterwarnings("ignore", "All-NaN slice encountered|Mean of empty slice", RuntimeWarning)
        for trip in trips:
            arc = obs + extra if trip.refit else obs
            arc = [dict(o, stn="568") for o in arc]
            extra.extend(_recover(dyn, gaia, Path(wdir) / "soda_tmp", trip, arc, mag, desig == "S03B007"))
    # A rank is a recorded review choice, not evidence of a linkage. Fail
    # closed if changes to the image reduction give an inconsistent arc.
    arc = [dict(o, stn="568") for o in obs + extra]
    fits_found = dyn.fit_single_opp(arc, return_all=True)
    limit = 0.28 if desig == "S03B007" else 0.25
    if not any(fit["rms_2d"] <= limit for fit in fits_found):
        raise ValueError(f"{desig}: no bound joint orbit within {limit} arcsec RMS")
    return extra
