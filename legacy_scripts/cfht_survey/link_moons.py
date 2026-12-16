import os, glob, json, time
import numpy as np
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import triplet_finder as tf
import find_tracklets as ft
import jup_orbit as jo
import verify_candidates as vc

PROJ = tf.PROJ
TRK_DIR = f"{PROJ}/tracklets"

def load_all_tracklets():
    trks = []
    for path in sorted(glob.glob(f"{TRK_DIR}/*.json")):
        fname = os.path.basename(path)
        with open(path) as f:
            cands = json.load(f)
        # Filter coherent single-CCD WCS glitch clusters (>=4 unknown tracklets on same ext with same velocity)
        by_ext = defaultdict(list)
        for idx, c in enumerate(cands):
            c["trk_uid"] = f"{fname[:-5]}_{idx:03d}"
            c["file_tag"] = fname[:-5]
            if c["known_moon"] is None:
                by_ext[c["dets"][0]["ext"]].append(c)
        bad_uids = set()
        for ext, lst in by_ext.items():
            if len(lst) < 4:
                continue
            for c in lst:
                n_sim = sum(1 for o in lst if np.hypot(o["vra"]-c["vra"], o["vdec"]-c["vdec"]) < 1.0)
                if n_sim >= 4:
                    bad_uids.add(c["trk_uid"])
        for c in cands:
            if c["trk_uid"] in bad_uids:
                continue
            if c["known_moon"] is None:
                if c["fwhm_med"] > 2.5 or c["rms"] > 0.20:
                    continue
                if np.hypot(c["vra"], c["vdec"]) < 0.9:
                    continue
                # Reject noisy bright-Moon March 12 faint tracklets entirely (prevents spurious 3rd-night noise links)
                if int(c["mjd_mid"]) == 52710 and (c["snr_med"] < 5.5 or c["rms"] > 0.12):
                    continue
                st = vc.check_stamp_quality(c)
                if st.get("is_cr_like", False):
                    continue
            trks.append(c)
    return trks

def exact_jup_pos_vel(mjd_utc, dyn):
    def jup_rd(mjd):
        ro, jt = dyn.obs_ssb_pos(mjd)
        tau = 0.025
        for _ in range(2):
            dv = dyn.sp_jup(jt - tau) - ro
            dist = np.linalg.norm(dv)
            tau = dist / jo.C_AU_DAY
        ra = np.rad2deg(np.arctan2(dv[1], dv[0]) % (2.0 * np.pi))
        dec = np.rad2deg(np.arcsin(np.clip(dv[2] / dist, -1.0, 1.0)))
        return ra, dec
    dt_h = 0.25
    r0, d0 = jup_rd(mjd_utc)
    rp, dp = jup_rd(mjd_utc + dt_h / 24.0)
    rm, dm = jup_rd(mjd_utc - dt_h / 24.0)
    cosd = np.cos(np.deg2rad(d0))
    vra = ((rp - rm + 180.0) % 360.0 - 180.0) * cosd * 3600.0 / (2.0 * dt_h)
    vdec = (dp - dm) * 3600.0 / (2.0 * dt_h)
    return r0, d0, vra, vdec

def rel_jup_pos_vel(trk, dyn):
    t = trk["mjd_mid"]
    jr, jd, jvra, jvdec = exact_jup_pos_vel(t, dyn)
    dx, dy = tf.radec_to_tan(trk["ra_mid"], trk["dec_mid"], jr, jd)
    return float(dx), float(dy), float(trk["vra"] - jvra), float(trk["vdec"] - jvdec)

_WORKER_DYN = None
_WORKER_POOL = None
_WORKER_TMIN = None
_WORKER_TMAX = None

def _init_worker(pool, tmin, tmax):
    global _WORKER_DYN, _WORKER_POOL, _WORKER_TMIN, _WORKER_TMAX
    _WORKER_DYN = jo.JupDynamics()
    _WORKER_POOL = pool
    _WORKER_TMIN = tmin
    _WORKER_TMAX = tmax

def is_physically_valid_orbit(el, strict=True):
    """Check physical Jovian irregular satellite orbital stability (Carruba et al. 2002; Nesvorny et al. 2003)."""
    if not el["bound"]:
        return False
    a_mkm = el["a_km"] / 1e6
    e = el["e"]
    inc = el["i"]
    q_mkm = el["q_km"] / 1e6
    Q_mkm = el["Q_km"] / 1e6
    if not strict:
        # Relaxed filter for 2-night intermediate links (before 3rd epoch breaks mirror/range degeneracy)
        return (5.0 <= a_mkm <= 42.0) and (e < 0.72) and (q_mkm > 3.5) and (Q_mkm < 55.0)
    # Strict Hill-sphere & Kozai stability for confirmed 3+ night orbits
    if 60.0 <= inc <= 130.0:
        return False  # Kozai-unstable polar gap
    if inc < 60.0:
        return (5.5 <= a_mkm <= 20.5) and (e < 0.55) and (q_mkm > 4.5) and (Q_mkm < 27.0)
    else:
        return (14.0 <= a_mkm <= 32.0) and (e < 0.58) and (q_mkm > 8.0) and (Q_mkm < 42.0)

def _fit_and_extend_pair(args):
    i, j = args
    ti, tj = _WORKER_POOL[i], _WORKER_POOL[j]
    mirrors = _WORKER_DYN.fit_observations(ti["dets"] + tj["dets"], return_both_mirrors=True, compute_cov=False, max_nfev=24)
    mirrors = sorted(
        [f for f in mirrors if f["rms_2d"] < 0.25 and is_physically_valid_orbit(f["elements"], strict=False)],
        key=lambda x: x["rms_2d"]
    )[:2]
    if not mirrors:
        return None
    best_overall = None
    for fit_m in mirrors:
        fit = fit_m
        members = [ti, tj]
        used_uids = {ti["trk_uid"], tj["trk_uid"]}
        for _pass in range(4):
            ev = _WORKER_DYN.propagate(fit["epoch_jd"], np.array(fit["y_fit"]), _WORKER_TMIN, _WORKER_TMAX, rtol=1e-8, atol=1e-10)
            med_mag = float(np.median([m["mag_med"] for m in members]))
            best_add = None
            for tk in _WORKER_POOL:
                if tk["trk_uid"] in used_uids:
                    continue
                if abs(tk["mag_med"] - med_mag) > 1.1:
                    continue
                min_dt = min(abs(tk["mjd_mid"] - m["mjd_mid"]) for m in members)
                if min_dt < 0.3:
                    continue
                ra_p, dec_p, _ = _WORKER_DYN.predict_radec(ev, tk["mjd_mid"])
                cosd = np.cos(np.deg2rad(dec_p))
                sep = np.hypot((tk["ra_mid"] - ra_p)*cosd, tk["dec_mid"] - dec_p) * 3600.0
                tol = min(1800.0, 55.0 * min_dt)
                if sep < tol:
                    # Also check predicted sky velocity before paying for full LM!
                    ra_p2, dec_p2, _ = _WORKER_DYN.predict_radec(ev, tk["mjd_mid"] + 1.0/24.0)
                    vra_p = ((ra_p2 - ra_p + 180.0) % 360.0 - 180.0) * cosd * 3600.0
                    vdec_p = (dec_p2 - dec_p) * 3600.0
                    if np.hypot(tk["vra"] - vra_p, tk["vdec"] - vdec_p) > 1.8:
                        continue
                    all_dets = [d for m in members for d in m["dets"]] + tk["dets"]
                    fit_new = _WORKER_DYN.fit_observations(all_dets, t0_jd=fit["epoch_jd"], y0_init=fit["y_fit"], compute_cov=False, max_nfev=24)
                    if fit_new is not None and fit_new["rms_2d"] < 0.22 and is_physically_valid_orbit(fit_new["elements"], strict=True):
                        if best_add is None or fit_new["rms_2d"] < best_add[1]["rms_2d"]:
                            best_add = (tk, fit_new)
            if best_add is not None:
                tk, fit = best_add
                members.append(tk)
                used_uids.add(tk["trk_uid"])
            else:
                break
        members.sort(key=lambda m: m["mjd_mid"])
        n_nights = len(set(int(m["mjd_mid"]) for m in members))
        cand_obj = {"members": members, "fit": fit, "n_nights": n_nights}
        if best_overall is None or (n_nights, fit["arc_days"], -fit["rms_2d"]) > (best_overall["n_nights"], best_overall["fit"]["arc_days"], -best_overall["fit"]["rms_2d"]):
            best_overall = cand_obj
    return best_overall

def link_tracklets(trks, dyn, include_known=True, max_workers=8):
    pool = [t for t in trks if (include_known or t["known_moon"] is None)]
    pool.sort(key=lambda t: t["mjd_mid"])
    rel = [rel_jup_pos_vel(t, dyn) for t in pool]
    n = len(pool)
    print(f"Linking {n} cleaned tracklets (include_known={include_known})...", flush=True)

    # Pre-filter candidate pairs:
    #  - Adjacent months: 10-38d (Feb<->Mar12, Feb<->Mar25, Mar12<->Mar25, Mar25<->Apr, Apr<->Jun)
    #  - Two-month skip:  50-72d (Feb<->Apr, Mar25<->Jun) for moons missed in Mar
    #  - Short-arc Feb:   0.7-5.0d (Feb24-26 <-> Feb28)
    cand_pairs = []
    for i in range(n):
        ti = pool[i]; xi, yi, vxi, vyi = rel[i]
        # Skip March 12 noisy single-night faint tracklets as seeds (still picked up in 3rd-epoch extension!)
        if int(ti["mjd_mid"]) == 52710 and ti["snr_med"] < 6.0 and ti["known_moon"] is None:
            continue
        for j in range(i + 1, n):
            tj = pool[j]
            if int(tj["mjd_mid"]) == 52710 and tj["snr_med"] < 6.0 and tj["known_moon"] is None:
                continue
            dt_d = tj["mjd_mid"] - ti["mjd_mid"]
            is_adj = (10.0 <= dt_d <= 38.0)
            is_skip = (50.0 <= dt_d <= 72.0)
            if not (is_adj or is_skip):
                continue
            if abs(ti["mag_med"] - tj["mag_med"]) > 1.1:
                continue
            xj, yj, vxj, vyj = rel[j]
            dt_h = dt_d * 24.0
            vbx, vby = (xj - xi) / dt_h, (yj - yi) / dt_h
            if np.hypot(vbx, vby) > 5.2:
                continue
            vax, vay = 0.5 * (vxi + vxj), 0.5 * (vyi + vyj)
            dv_chord = np.hypot(vbx - vax, vby - vay)
            dv_end = np.hypot(vxj - vxi, vyj - vyi)
            if is_adj:
                if dv_chord > 1.20 or dv_end > 1.1 + 0.09 * dt_d:
                    continue
            else:  # is_skip (50-72d, 60-day linkages!)
                if ti["known_moon"] is None and tj["known_moon"] is None and (ti["dv_jup"] > 3.8 or tj["dv_jup"] > 3.8):
                    continue
                if dv_chord > 1.85 or dv_end > 5.2:
                    continue
            cand_pairs.append((i, j))

    print(f"Pre-filtered {len(cand_pairs)} clean candidate pairs (short + 10-38d + 50-72d). Running {max_workers}-core fit+extend...", flush=True)
    t_min_jd = min(t["mjd_mid"] for t in pool) + 2400000.5 - 2.0
    t_max_jd = max(t["mjd_mid"] for t in pool) + 2400000.5 + 2.0
    t0 = time.time()
    linked_sets = []
    done = 0
    with ProcessPoolExecutor(max_workers=max_workers, initializer=_init_worker, initargs=(pool, t_min_jd, t_max_jd)) as ex:
        for res in ex.map(_fit_and_extend_pair, cand_pairs, chunksize=max(1, min(12, len(cand_pairs)//(max_workers*4) + 1))):
            done += 1
            if res is not None:
                linked_sets.append(res)
            if done % 50 == 0 or done == len(cand_pairs):
                print(f"  progress: {done}/{len(cand_pairs)} pairs -> {len(linked_sets)} bound ({time.time()-t0:.1f}s)", flush=True)
    print(f"Finished {len(cand_pairs)} pairs -> {len(linked_sets)} bound multi-epoch solutions in {time.time()-t0:.1f}s.", flush=True)

    # Deduplicate overlapping linked sets:
    #  - Always prefer >=3 nights over 2 nights (most nights, longest arc, lowest RMS)
    #  - Among 2-night pairs, prefer LOWEST RMS FIRST so a noisy 60d false cross-link never steals a clean 30d true pair!
    def _sort_key(x):
        if x["n_nights"] >= 3:
            return (1, x["n_nights"], x["fit"]["arc_days"], -x["fit"]["rms_2d"])
        else:
            return (0, 0, -x["fit"]["rms_2d"], x["fit"]["arc_days"])
    linked_sets.sort(key=_sort_key, reverse=True)
    final_links = []
    claimed = set()
    for item in linked_sets:
        uids = {m["trk_uid"] for m in item["members"]}
        if len(uids & claimed) > 0:
            continue
        claimed |= uids
        final_links.append(item)
    return final_links

if __name__ == "__main__":
    import sys
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    dyn = jo.JupDynamics()
    trks = load_all_tracklets()
    print(f"Loaded {len(trks)} cleaned non-CR tracklets ({sum(1 for t in trks if t['known_moon'])} known, {sum(1 for t in trks if not t['known_moon'])} unknown)", flush=True)
    links = link_tracklets(trks, dyn, include_known=True, max_workers=workers)
    print(f"\nTotal linked multi-epoch bound Jovicentric orbits: {len(links)}")
    print("=== 3+ NIGHT OR >=45d (60-DAY) OR KNOWN LINKAGES ===")
    n_new = 0
    for lk in links:
        ms = lk["members"]; f = lk["fit"]; el = f["elements"]
        knames = sorted(set(m["known_moon"] for m in ms if m["known_moon"]))
        if knames:
            tag = f"KNOWN:{','.join(knames)}"
        else:
            n_new += 1
            tag = f"NEW_{n_new:03d}"
        if lk["n_nights"] >= 3 or f["arc_days"] >= 45.0 or knames:
            mags = [d["mag"] for m in ms for d in m["dets"]]
            mjds = [d["mjd"] for m in ms for d in m["dets"]]
            hr, hv = jo.compute_absmag_H(mags, mjds, dyn)
            print(f"  {tag:18s} nights={lk['n_nights']} trk={len(ms)} obs={f['n_obs']:2d} arc={f['arc_days']:5.1f}d rms={f['rms_2d']:.3f}\" a={el['a_km']/1e6:5.2f}Mkm e={el['e']:.3f} i={el['i']:6.2f}deg R={np.median(mags):.2f} H_V={hv:.2f}")
    print(f"\nSummary: {sum(1 for l in links if l['n_nights']>=3)} orbits with >=3 nights, {sum(1 for l in links if l['fit']['arc_days']>=45.0)} orbits with >=45d arc (60d linkages), {sum(1 for l in links if l['n_nights']==2)} orbits with 2 nights.")
    with open(f"{PROJ}/linked_candidates.json", "w") as f:
        json.dump(links, f, indent=2)
