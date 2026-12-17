"""Post-discovery replay of the archived human selections, not a blind filter."""
import csv
import math
import urllib.request
from io import BytesIO

import numpy as np
import sep
from astropy.io import fits

from .config import DATA_DIR
from .imaging import clean_subaru_wcs, SSL_CTX
from .subaru import Frame, fit


def reviewed_tracks(tracks):
    """Identify previously inspected tracklets by one coarse detector location.

    The original SUB and R2 numbers depended on the order of rejected seeds.
    Never assign a historical name by discovery order or by JMRD position.
    """
    with (DATA_DIR / "survey/subaru_review.csv").open() as stream:
        decisions = list(csv.DictReader(stream))
    selected = []
    for row in decisions:
        name = row["designation"]
        matches = [tr for tr in tracks if any(
            o["obs_id"] == row["exposure"] and o["ccd"] == int(row["ccd"])
            and math.hypot(o["x"] - float(row["x"]), o["y"] - float(row["y"])) < 8
            for o in tr["obs"])]
        if len(matches) != 1:
            raise ValueError(f"{name}: expected one blind track at reviewed location, found {len(matches)}")
        selected.append((row, matches[0]))
    return selected


def measure_stamp(wdir, frame, ra, dec):
    """Re-centroid a faint missed visit within four pixels of the track prediction."""
    circle = f"{ra:.5f}+{dec:.5f}+0.00220"
    stamp = wdir / "stamps" / f"{frame.oid}_{circle}.fits"
    if stamp.exists():
        raw = stamp.read_bytes()
    else:
        url = ("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?"
               f"ID=cadc:SUBARUCADC/{frame.oid}p.fits.fz&CIRCLE={circle}")
        with urllib.request.urlopen(url, timeout=60, context=SSL_CTX) as response:
            raw = response.read()
    with fits.open(BytesIO(raw)) as hdul:
        h = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
        img, header = h.data.astype(float), h.header
    stamp.parent.mkdir(parents=True, exist_ok=True)
    if not stamp.exists():
        stamp.write_bytes(raw)
    wcs = clean_subaru_wcs(header)
    cx, cy = wcs.all_world2pix([[ra, dec]], 0)[0]
    sky = img[np.isfinite(img) & (img != 0)]
    med = np.median(sky)
    rms = 1.4826 * np.median(abs(sky-med))
    sub = np.ascontiguousarray(img - med)
    x0, y0 = max(0, round(cx)-4), max(0, round(cy)-4)
    box = sub[y0:round(cy)+5, x0:round(cx)+5]
    y, x = np.unravel_index(np.nanargmax(box), box.shape)
    x, y = np.array([float(x0+x)]), np.array([float(y0+y)])
    xw, yw, flag = sep.winpos(sub, x, y, 1.8)
    if not flag[0] and math.hypot(xw[0]-cx, yw[0]-cy) < 5:
        x, y = xw, yw
    flux, err, _ = sep.sum_circle(sub, x, y, 3.5, err=rms, gain=2.6)
    if not (err[0] > 0 and flux[0] >= 4.5 * err[0]):
        raise ValueError(f"No significant source in {stamp}")
    ra_m, dec_m = wcs.all_pix2world(x, y, 0)
    mag = header["PHOTZP"] - 2.5 * math.log10(flux[0]) - 0.15
    return dict(obs_id=frame.oid, mjd=frame.mjd, ra=float(ra_m[0]), dec=float(dec_m[0]),
                mag=round(mag, 2), snr=float(flux[0]/err[0]))


def complete_subaru(wdir, row, obs):
    """Predict extra visits from the blind seed alone, before adding any of them."""
    result = list(obs)
    for method in ("catalog_check", "stamp_check"):
        oid = row[method]
        if not oid or any(o["obs_id"] == oid for o in obs):
            continue
        frame = Frame(wdir / "catalogs" / f"{oid}.npz")
        t = np.array([o["mjd"] - frame.mjd for o in obs]) * 24
        xy = np.array([[o["ra"], o["dec"]] for o in obs])
        ra, dec = fit(t, xy)[0][0]
        if method == "catalog_check":
            distance, i = frame.tree.query(frame.project(ra, dec)[0])
            if distance > 1.2:
                raise ValueError(f"Missing predicted detection in {oid}")
            result.append(frame.detection(i))
        else:
            result.append(measure_stamp(wdir, frame, ra, dec))
    return sorted(result, key=lambda o: o["mjd"])


def replay_review(wdir, tracks):
    from .cfht_followup import follow_up

    reviewed = []
    for row, seed in reviewed_tracks(tracks):
        name = row["designation"]
        obs = complete_subaru(wdir, row, seed["obs"])
        if row["cfht"]:
            obs.extend(follow_up(wdir, name, obs))
        print(f"{name} <- {seed['desig']} ({len(obs)} observations)", flush=True)
        reviewed.append(dict(desig=name, seed=seed["desig"], review_note=row["review_note"], obs=obs))
    return reviewed
