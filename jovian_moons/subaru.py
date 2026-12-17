"""Blind Suprime-Cam tracklets. Survey cuts follow run2_high_recall and wave 2.

Positions are in degrees, lengths in arcseconds and rates in arcseconds/hour.
No object designations or follow-up measurements enter this module.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree

from .config import DATA_DIR, EPHEMERIS_DIR
from .dynamics import AU_KM
from .imaging import radec_to_tan


@lru_cache(maxsize=1)
def _jupiter_splines():
    raw = json.loads((EPHEMERIS_DIR / "jupiter_0203.json").read_text())
    return {key: CubicSpline(d["mjd"], np.column_stack([d[k] for k in
            ("ra", "dec", "vra", "vdec", "delta")]), extrapolate=False)
            for key, d in raw.items()}


@lru_cache(maxsize=512)
def jupiter(mjd):
    """Survey Horizons 568 astrometric position, sky rate and range (AU)."""
    state = _jupiter_splines()["2002_Jan" if mjd < 52500 else "2003_FebMar"](mjd)
    if not np.isfinite(state).all():
        raise ValueError(f"MJD {mjd} outside the Subaru survey ephemeris")
    return state


REQUIRED_COLUMNS = {"x", "y", "r50", "peak", "elong", "ra", "dec", "mag", "snr", "ccd"}


class Frame:
    def __init__(self, path):
        with np.load(path) as data:
            if not REQUIRED_COLUMNS.issubset(data.files):
                raise ValueError(f"Obsolete catalog {path}; rerun --extract-all to rebuild it")
            self.oid = str(data["obs_id"]) if "obs_id" in data else path.stem
            self.oid = self.oid or path.stem
            self.ra, self.dec = data["ra"], data["dec"]
            self.mag, self.snr = data["mag"].astype(float), data["snr"]
            self.ccd = data["ccd"]
            # Original step2 catalogs store metadata in a sidecar and have
            # uncorrected PHOTZP=0 chips. Portable catalogs are already fixed.
            if "mjd" in data:
                self.mjd = float(data["mjd"])
                seeing = float(data.get("fwhm_arcsec", 0.7))
            else:
                meta = json.loads(path.with_suffix(".json").read_text())
                self.mjd = meta["mjd_mid"]
                seeing = meta.get("fwhm_arcsec", 0.7)
                for chip in np.unique(self.ccd):
                    rows = self.ccd == chip
                    if np.median(self.mag[rows]) < 10:
                        self.mag[rows] += meta["zp_med"]
            self.x, self.y = data["x"], data["y"]
            radius, self.elong = data["r50"], data["elong"]
            stars = ((self.snr > 25) & (self.snr < 350) & (data["peak"] < 22000)
                     & (radius > 0.9) & (radius < 5) & (self.elong < 1.5))
            psf = np.median(radius[stars]) if stars.sum() >= 15 else max(1.5, seeing / 0.40)
            self.ratio = radius / psf
            self.good = ((self.snr >= 3.5) & (self.elong <= 3)
                         & (radius >= max(0.80, 0.45 * psf))
                         & (radius <= min(6.0, 2.20 * psf)))
        self.center = np.array([np.median(self.ra), np.median(self.dec)])
        self.bounds = (self.ra.min(), self.ra.max(), self.dec.min(), self.dec.max())
        self.tree = cKDTree(self.project(self.ra, self.dec))

    def project(self, ra, dec):
        return np.column_stack(radec_to_tan(ra, dec, *self.center))

    def detection(self, i):
        return dict(obs_id=self.oid, mjd=self.mjd, idx=int(i), ccd=int(self.ccd[i]),
                    ra=float(self.ra[i]), dec=float(self.dec[i]), mag=float(self.mag[i]),
                    snr=float(self.snr[i]), x=float(self.x[i]), y=float(self.y[i]),
                    r50_ratio=round(float(self.ratio[i]), 2), elong=float(self.elong[i]))

    def filter_moving(self, frames, bright):
        """Reject against *all* overlapping catalogs, not just this pointing.

        Do not veto from near-simultaneous visits (notably the Mar 7 doublet).
        Keep full trees for later forced checks, and index only survivors here.
        """
        if self.mjd > 52500:
            xy = np.column_stack([self.ra * np.cos(np.radians(18)), self.dec])
            self.good &= bright.query(xy, distance_upper_bound=22/3600)[0] >= 22/3600
        a, b, c, d = self.bounds
        for other in frames:
            minutes = abs(self.mjd - other.mjd) * 1440
            if not 10 <= minutes < 2 * 1440:
                continue
            e, f, g, h = other.bounds
            if a > f or b < e or c > h or d < g:
                continue
            idx = np.flatnonzero(self.good & (self.ra >= e-.001) & (self.ra <= f+.001)
                                 & (self.dec >= g-.001) & (self.dec <= h+.001))
            points = other.project(self.ra[idx], self.dec[idx])
            dist = other.tree.query(points, distance_upper_bound=0.90)[0]
            self.good[idx[dist < 0.90]] = False
        self.moving = np.flatnonzero(self.good)
        self.moving_tree = cKDTree(self.tree.data[self.moving])


def pointings(night, frames):
    # Mar 7 had wider dithers. Group by the running centroid, not target name.
    groups = []
    for frame in frames:
        for group in groups:
            center = np.mean([f.center for f in group], axis=0)
            dx, dy = frame.center - center
            if math.hypot(dx * math.cos(math.radians(center[1])), dy) < (0.40 if night == 52705 else 0.12):
                group.append(frame)
                break
        else:
            groups.append([frame])
    return groups


def fit(t, xy, quadratic=False):
    """Least squares in two coordinates with t in hours relative to a local epoch."""
    columns = [np.ones_like(t), t]
    if quadratic:
        columns.append(0.5 * t**2)
    design = np.column_stack(columns)
    coef = np.linalg.lstsq(design, xy, rcond=None)[0]
    squared = np.sum((xy - design @ coef)**2, axis=1)
    return coef, math.sqrt(squared.mean()), math.sqrt(squared.max())


def keys(obs):
    return {(o["obs_id"], o["idx"]) for o in obs}


def seeds(group):
    """Seed with any sufficiently separated pair, then test every other visit."""
    rate = jupiter(float(np.mean([f.mjd for f in group])))[2:4]
    pts = [group[0].project(f.ra[f.moving], f.dec[f.moving]) for f in group]
    trees = [cKDTree(p) for p in pts]
    triples, pairs = {}, []
    for i, j in combinations(range(len(group)), 2):
        a, b = group[i], group[j]
        dt = (b.mjd - a.mjd) * 24
        if dt < 0.15:
            continue
        neighbors = trees[j].query_ball_point(pts[i] + rate * dt, 4.3 * dt)
        for u, matches in enumerate(neighbors):
            for v in matches:
                ia, ib = a.moving[u], b.moving[v]
                dm = abs(a.mag[ia] - b.mag[ib])
                if dm > 1.25:
                    continue
                vel = (pts[j][v] - pts[i][u]) / dt
                if dt >= 0.25 and dm <= 0.95:
                    pairs.append((a, ia, b, ib, vel))
                hits = {i: u, j: v}
                for k, f in enumerate(group):
                    if k in hits:
                        continue
                    span = (f.mjd - a.mjd) * 24
                    pred = pts[i][u] + vel * span
                    tol = np.clip(0.55 + 0.35 * abs(span) / max(dt, 0.25), 0.85, 1.8)
                    options = [n for n in trees[k].query_ball_point(pred, tol)
                               if abs(f.mag[f.moving[n]] - (a.mag[ia]+b.mag[ib])/2) <= 1.25]
                    if options:
                        hits[k] = min(options, key=lambda n: np.linalg.norm(pts[k][n] - pred))
                sig = tuple(sorted(hits.items()))
                if len(sig) < 3 or sig in triples:
                    continue
                obs = [group[k].detection(group[k].moving[n]) for k, n in sig]
                t = np.array([(o["mjd"] - obs[0]["mjd"]) * 24 for o in obs])
                coef, rms, peak = fit(t, np.array([pts[k][n] for k, n in sig]))
                if (rms <= 0.45 and peak <= 0.70 and np.linalg.norm(coef[1]-rate) <= 4.3
                        and t[-1] >= 0.30 and np.ptp([o["mag"] for o in obs]) <= 1.35
                        and np.median([o["snr"] for o in obs]) >= 3.7):
                    triples[sig] = (obs, coef[1], rms)
    return triples.values(), pairs


def extend(obs, velocity, adjacent):
    """Find a consistent adjacent-night subset after subtracting Jupiter's curvature."""
    if not adjacent:
        return None
    t0 = sum(o["mjd"] for o in obs) / len(obs)
    center = np.mean([[o["ra"], o["dec"]] for o in obs], axis=0)
    scale = np.array([3600 * math.cos(math.radians(center[1])), 3600])
    rel = velocity - jupiter(t0)[2:4]
    span = (obs[-1]["mjd"] - obs[0]["mjd"]) * 24
    radius = min(35, max(10, 4 + 10.8 / max(span, 0.35)))
    mag = np.median([o["mag"] for o in obs])
    candidates = []
    for f in adjacent:
        dt = (f.mjd - t0) * 24
        ra, dec = center + jupiter(f.mjd)[:2] - jupiter(t0)[:2] + rel * dt / scale
        a, b, c, d = f.bounds
        if not (a-.02 < ra < b+.02 and c-.02 < dec < d+.02):
            continue
        for k in f.moving_tree.query_ball_point(f.project(ra, dec)[0], radius):
            i = f.moving[k]
            if abs(f.mag[i] - mag) <= 1.2:
                candidates.append(f.detection(i))
    if not candidates:
        return None

    all_obs = obs + candidates
    t = np.array([(o["mjd"] - t0)*24 for o in all_obs])
    xy = np.array([([o["ra"], o["dec"]] - jupiter(o["mjd"])[:2]) * scale for o in all_obs])
    base = list(range(len(obs)))
    best = None
    for k in range(len(obs), len(t)):
        trial = base + [k]
        coef, rms, _ = fit(t[trial], xy[trial])
        if rms > 0.65 or np.linalg.norm(coef[1]) > 4.3 or np.linalg.norm(coef[1]-rel) > 1.2:
            continue
        residual = np.linalg.norm(xy - coef[0] - t[:, None]*coef[1], axis=1)
        chosen = {all_obs[k]["obs_id"]: k}
        for i in residual.argsort():
            if i >= len(obs) and residual[i] < 0.75:
                chosen.setdefault(all_obs[i]["obs_id"], i)
        use = base + list(chosen.values())
        coef, linear, _ = fit(t[use], xy[use])
        rms = linear
        if len(use) >= 4:
            quad, rms, _ = fit(t[use], xy[use], quadratic=True)
            if np.linalg.norm(quad[2]) > 0.08:
                continue
        if rms <= 0.42 and linear <= 0.85 and (not best or (len(use), -rms) > (len(best[0]), -best[1])):
            linked = sorted((all_obs[i] for i in use), key=lambda o: o["mjd"])
            best = linked, rms, np.linalg.norm(coef[1]-rel)
    return best


def pair_tracks(group, pairs, adjacent, claimed):
    center = np.mean([f.center for f in group], axis=0)
    scale = [math.cos(math.radians(center[1])), 1]
    overlap = any(max(abs(f.center - center)*scale) < 0.45 for f in adjacent)
    for a, i, b, j, vel in pairs:
        if (a.oid, i) in claimed or (b.oid, j) in claimed:
            continue
        obs = [a.detection(i), b.detection(j)]
        if overlap and (link := extend(obs, vel, adjacent)):
            linked, rms, dv = link
            dm = np.ptp([o["mag"] for o in linked])
            snr = [o["snr"] for o in linked]
            if len(linked) >= 4 and rms <= 0.38 and dv <= 0.85 and dm <= 1.35 and np.median(snr) >= 3.6:
                yield "L2_2n_4plus", linked, rms
                continue
            if (len(linked) == 3 and rms <= 0.16 and dv <= 0.40 and dm <= 0.90
                    and min(snr) >= 4 and np.median(snr) >= 5.5):
                yield "L3_2n_2plus1", linked, rms
                continue
        snr = min(a.snr[i], b.snr[j])
        dm = abs(a.mag[i] - b.mag[j])
        ratios = a.ratio[i], b.ratio[j]
        elong = max(a.elong[i], b.elong[j])
        dv = np.linalg.norm(vel - jupiter((a.mjd+b.mjd)/2)[2:4])
        if min(ratios) < 0.65:
            continue
        if (len(group) == 2 and not overlap and snr >= 6.5 and dm <= 0.50
                and max(ratios) <= 1.55 and elong <= 2.3 and dv <= 3.8):
            yield "L4_n2_only_pair", obs, 0.0
        elif (snr >= 9.5 and dm <= 0.35 and max(ratios) <= 1.35 and elong <= 1.9
              and dv <= 3.2 and (a.mjd < 52700 or len(group) < 4)):
            yield "L5_any_pair", obs, 0.0


def tracklet(layer, obs, rms):
    mid = obs[len(obs)//2]
    ra, dec = mid["ra"], mid["dec"]
    t = np.array([(o["mjd"] - mid["mjd"]) * 24 for o in obs])
    xy = np.column_stack(radec_to_tan([o["ra"] for o in obs], [o["dec"] for o in obs], ra, dec))
    coef, _, _ = fit(t, xy)
    jr, jd, vx, vy, delta = jupiter(mid["mjd"])
    dv = math.hypot(*(coef[1] - [vx, vy]))
    distance = delta * AU_KM
    sep = math.hypot((ra-jr) * math.cos(math.radians(dec)), dec-jd)
    projected = max(math.radians(sep) * distance, 1e6)
    escape = math.sqrt(2 * 126712764.1 / projected) * 3600 * 206264.806247 / distance
    return dict(layer=layer, obs=obs, rms_arcsec=rms, vra=float(coef[1, 0]),
                vdec=float(coef[1, 1]), dv_jup=dv, bound_ok=bool(dv <= escape+0.55),
                med_mag=float(np.median([o["mag"] for o in obs])))


def find_tracks(paths):
    frames = sorted((Frame(path) for path in paths), key=lambda f: f.mjd)
    stars = np.loadtxt(DATA_DIR / "survey/subaru_bright_stars.csv", skiprows=1, delimiter=",")
    stars[:, 0] *= np.cos(np.radians(18))
    bright = cKDTree(stars)
    nights = defaultdict(list)
    for frame in frames:
        frame.filter_moving(frames, bright)
        nights[int(frame.mjd)].append(frame)

    tracks, pending, claimed = [], [], set()
    for night, visits in nights.items():
        adjacent = nights.get(night-1, []) + nights.get(night+1, [])
        for group in pointings(night, visits):
            if len(group) < 2:
                continue
            triples, pairs = seeds(group)
            pending.append((group, pairs, adjacent))
            for obs, vel, rms in triples:
                link = extend(obs, vel, adjacent)
                if link:
                    obs, rms, _ = link
                claimed.update(keys(obs))
                tracks.append(("L1_triplet_2n" if link else "L1_triplet", obs, rms))
    for group, pairs, adjacent in pending:
        tracks.extend(pair_tracks(group, pairs, adjacent, claimed))

    # Keep the strongest solution for overlapping seeds, not one per seed pair.
    order = ["L1_triplet_2n", "L2_2n_4plus", "L1_triplet", "L3_2n_2plus1",
             "L4_n2_only_pair", "L5_any_pair"]
    tracks.sort(key=lambda tr: (order.index(tr[0]), -len(tr[1]), tr[2],
                                -np.median([o["snr"] for o in tr[1]])))
    used = set()
    for layer, obs, rms in tracks:
        ids = keys(obs)
        if len(ids & used) >= (1 if len(obs) == 2 else 2):
            continue
        tr = tracklet(layer, obs, rms)
        if tr["bound_ok"]:
            used.update(ids)
            yield tr
