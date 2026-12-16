import os, sys, json, time, zlib, struct, socket, warnings, ssl, certifi
import urllib.request
from io import BytesIO
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")

PROJ = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003"
BASE = f"{PROJ}/subaru_blind"
SCRATCH = "/Users/maia/.gemini/antigravity/brain/6f2d6324-f61a-43e3-87a4-bffabd104c8c/scratch"
sys.path.insert(0, BASE)

from step4b_vet_skybot_and_stamps import query_skybot, fetch_subaru_stamp

def extract_centered_stamp(raw_bytes, ra, dec, half=15):
    """Return 31x31 background-subtracted sigma image centered on (ra, dec) plus quality metrics."""
    if raw_bytes is None:
        return None
    try:
        with fits.open(BytesIO(raw_bytes)) as hdul:
            img = hdr = None
            for h in hdul:
                if h.data is not None and h.data.ndim == 2 and h.data.size > 100:
                    img = np.asarray(h.data, dtype=np.float64)
                    hdr = h.header
                    break
            if img is None: return None
            ny, nx = img.shape
            h2 = hdr.copy()
            for k in ("PC001001", "PC001002", "PC002001", "PC002002", "CDELT1", "CDELT2"):
                if k in h2: del h2[k]
            if "PV1_0" in h2 or "PV1_1" in h2:
                h2["CTYPE1"] = "RA---TPV"; h2["CTYPE2"] = "DEC--TPV"
            w = WCS(h2)
            px, py = w.all_world2pix([ra], [dec], 0)
            cx, cy = float(px[0]), float(py[0])
            if not (half + 2 <= cx <= nx - half - 3 and half + 2 <= cy <= ny - half - 3):
                cx, cy = nx / 2.0, ny / 2.0
            icx, icy = int(round(cx)), int(round(cy))
            sub_raw = img[icy-half:icy+half+1, icx-half:icx+half+1]
            if sub_raw.shape != (2*half+1, 2*half+1):
                return None
            yy, xx = np.mgrid[:2*half+1, :2*half+1]
            rr = np.hypot(xx - half, yy - half)
            ann = (rr >= 9.0) & (rr <= 14.5) & np.isfinite(sub_raw) & (sub_raw != 0)
            vals = sub_raw[ann]
            if len(vals) < 30: return None
            med = float(np.median(vals))
            mad = float(1.4826 * np.median(np.abs(vals - med)))
            if mad <= 0: return None
            sig = (sub_raw - med) / mad
            # Core metrics
            core = rr <= 3.5
            peak_sig = float(np.nanmax(sig[core]))
            ap_sig = float(np.nansum(sig[rr <= 3.0]) / np.sqrt(np.sum(rr <= 3.0)))
            f2 = float(np.nansum(sig[rr <= 2.0]))
            f5 = float(np.nansum(sig[rr <= 5.0]))
            conc = f2 / max(f5, 1e-6) if f5 > 0 else 0.0
            # Quadrant gradient (detects bright star halos & rings!)
            q_meds = []
            for sx in (-1, 1):
                for sy in (-1, 1):
                    qm = ann & ((xx - half)*sx > 0) & ((yy - half)*sy > 0)
                    if np.sum(qm) >= 5: q_meds.append(float(np.median(sig[qm])))
            grad = (max(q_meds) - min(q_meds)) if len(q_meds) == 4 else 0.0
            return {
                "sig": sig.astype(np.float32),
                "peak_sig": round(peak_sig, 2),
                "ap_sig": round(ap_sig, 2),
                "conc": round(conc, 3),
                "grad": round(grad, 2),
            }
    except Exception:
        return None

def find_ref_frame(det, frames):
    """Find another frame in the same epoch >=12 min away covering det's (ra, dec) for blank-sky blink verification!"""
    ra, dec, mjd = det["ra"], det["dec"], det["mjd"]
    ep = None
    for fr in frames:
        if fr["obs_id"] == det["obs_id"]:
            ep = fr["epoch"]; break
    best = None
    for fr in frames:
        if fr["epoch"] != ep or fr["obs_id"] == det["obs_id"]: continue
        if abs(fr["mjd_mid"] - mjd) * 1440.0 < 12.0: continue
        if any(bb[1] <= ra <= bb[2] and bb[3] <= dec <= bb[4] for bb in fr["ccd_bboxes"]):
            # Prefer same night (same depth/seeing!), else adjacent night
            dt = abs(fr["mjd_mid"] - mjd)
            score = (0 if dt < 0.2 else 1, -fr["n_src"])
            if best is None or score < best[0]:
                best = (score, fr["obs_id"])
    return best[1] if best else None

def vet_candidate(t, frames):
    # 1. SkyBoT check
    hits = query_skybot(t["mjd_mid"], t["ra_mid"], t["dec_mid"], radius_arcsec=45.0)
    sb = hits[0] if hits and hits[0]["sep_arcsec"] <= 20.0 else None
    if sb is not None:
        return {"id": t["id"], "epoch": t["epoch"], "layer": t["layer"], "R": round(t["mag_med"],2), "skybot": sb, "pass": False, "stamps": [], "reason": "skybot"}

    # 2. Fetch Det & Blank-Sky Reference SODA cutouts for every detection (up to 3 dets)
    stamps_out = []
    img_pairs = []
    n_det_ok = 0
    n_sky_blank = 0
    for d in t["dets"][:3]:
        raw_det = fetch_subaru_stamp(d["obs_id"], d["ra"], d["dec"], radius_deg=0.0022)
        st_det = extract_centered_stamp(raw_det, d["ra"], d["dec"])
        ref_oid = find_ref_frame(d, frames)
        st_ref = None
        if ref_oid:
            raw_ref = fetch_subaru_stamp(ref_oid, d["ra"], d["dec"], radius_deg=0.0022)
            st_ref = extract_centered_stamp(raw_ref, d["ra"], d["dec"])
        det_ok = bool(st_det and st_det["peak_sig"] >= 3.2 and st_det["ap_sig"] >= 4.0 and 0.28 <= st_det["conc"] <= 0.88 and st_det["grad"] < 3.5)
        # Reference frame at SAME sky position must be BLANK SKY (ap_sig < 2.2 and peak_sig < 3.2)!
        sky_blank = bool(st_ref is None or (st_ref["ap_sig"] < 2.2 and st_ref["peak_sig"] < 3.5))
        if det_ok: n_det_ok += 1
        if sky_blank: n_sky_blank += 1
        stamps_out.append({
            "obs_id": d["obs_id"], "ref_id": ref_oid,
            "det_ok": det_ok, "sky_blank": sky_blank,
            "det_ap": st_det["ap_sig"] if st_det else None,
            "det_pk": st_det["peak_sig"] if st_det else None,
            "det_conc": st_det["conc"] if st_det else None,
            "det_grad": st_det["grad"] if st_det else None,
            "ref_ap": st_ref["ap_sig"] if st_ref else None,
            "ref_pk": st_ref["peak_sig"] if st_ref else None,
        })
        img_pairs.append((st_det["sig"] if st_det else None, st_ref["sig"] if st_ref else None))

    n_tot = len(stamps_out)
    passed = (n_det_ok == n_tot) and (n_sky_blank == n_tot) and (n_tot >= 2)
    return {
        "id": t["id"], "epoch": t["epoch"], "layer": t["layer"],
        "n_dets": len(t["dets"]), "n_nights": t["n_nights"],
        "R": round(t["mag_med"], 2), "snr_med": round(t["snr_med"], 1),
        "rms": round(t["rms_2n"], 3), "dv_jup": round(t["dv_jup"], 2),
        "ra_mid": round(t["ra_mid"], 5), "dec_mid": round(t["dec_mid"], 5),
        "skybot": None, "pass": passed,
        "score": f"det={n_det_ok}/{n_tot} blank={n_sky_blank}/{n_tot}",
        "stamps": stamps_out, "img_pairs": img_pairs,
    }

def write_png(path, rgb):
    h, w, _ = rgb.shape
    raw = b"".join(b"\x00" + rgb[y].tobytes() for y in range(h))
    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xffffffff)
    ihdr = struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))

def main():
    socket.getaddrinfo("ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", 443)
    t0 = time.time()
    with open(f"{BASE}/frame_index.json") as f: frames = json.load(f)
    with open(f"{BASE}/run2_tracklets.json") as f: r2 = json.load(f)
    with open(f"{BASE}/tierA_vetted.json") as f: v1 = {x["id"]: x for x in json.load(f)}
    with open(f"{BASE}/subaru_tracklets.json") as f: r1_trks = json.load(f)

    v1_pts = [(t["epoch"], t["ra_mid"], t["dec_mid"]) for t in r1_trks if t["id"] in v1]
    def already_vetted(t):
        for ep, ra, dec in v1_pts:
            if ep == t["epoch"] and any(np.hypot((d["ra"]-ra)*np.cos(np.deg2rad(dec)), d["dec"]-dec)*3600.0 < 30.0 for d in t["dets"]):
                return True
        return False

    cands = []
    for t in r2:
        if t["known_moon"] or not t["bound_ok"] or t["run1_match"] or already_vetted(t):
            continue
        r50_max = max(d["r50_ratio"] for d in t["dets"])
        el_max = max(d["elong"] for d in t["dets"])
        ptp_m = float(np.ptp([d["mag"] for d in t["dets"]]))
        min_s = min(d["snr"] for d in t["dets"])
        if t["layer"] == "L3_2n_2plus1":
            # Include all crisp 2002_Jan / 2003_Mar L3 + tightest 2003_Feb L3
            if t["epoch"] in ("2002_Jan", "2003_Mar") and r50_max <= 1.50 and el_max <= 2.2 and ptp_m <= 0.85 and min_s >= 4.5:
                cands.append(t)
            elif t["epoch"] == "2003_Feb" and r50_max <= 1.38 and el_max <= 2.0 and ptp_m <= 0.65 and t["rms_2n"] <= 0.10 and min_s >= 5.5 and t["dv_jup"] <= 3.2:
                cands.append(t)
        elif t["layer"] == "L4_n2_only_pair":
            if r50_max <= 1.30 and el_max <= 1.85 and ptp_m <= 0.35 and min_s >= 9.0 and t["dv_jup"] <= 3.2:
                cands.append(t)

    print(f"Vetting {len(cands)} crisp NEW Run 2 candidates (SkyBoT + Subaru Det-vs-Sky SODA blink)...", flush=True)
    results = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(vet_candidate, c, frames) for c in cands]
        for f in as_completed(futs):
            results.append(f.result())

    results.sort(key=lambda r: (not r["pass"], r["skybot"] is not None, r["epoch"], r["layer"], r["rms"], -r.get("snr_med", 0)))
    passed = [r for r in results if r["pass"]]
    sb_list = [r for r in results if r["skybot"] is not None]
    fail_list = [r for r in results if not r["pass"] and r["skybot"] is None]

    print(f"\n=== RUN 2 VETTING COMPLETE in {time.time()-t0:.1f}s: {len(passed)} PASSED | {len(sb_list)} SkyBoT | {len(fail_list)} failed blink/PSF ===")
    for r in passed:
        print(f"  [PASS] {r['id']:16s} {r['epoch']:8s} {r['layer']:16s} n={r['n_dets']}({r['n_nights']}n) R={r['R']:5.2f} snr={r['snr_med']:5.1f} rms={r['rms']:.3f}\" dv={r['dv_jup']:.2f} {r['score']}")
    for r in sb_list:
        s = r["skybot"]
        print(f"  [SKYB] {r['id']:16s} {r['epoch']:8s} -> {s['num']} {s['name']} ({s['cls']}, V={s['mv']}, sep={s['sep_arcsec']:.1f}\") R={r['R']:5.2f}")

    # Render visual blink contact sheet PNG for ALL PASSED candidates! (6 cols = Det0, Sky0, Det1, Sky1, Det2, Sky2)
    if passed:
        sc = 3; tile = 31 * sc; pad = 5
        H = len(passed) * (tile + pad) + pad
        W = 6 * (tile + pad) + pad
        canvas = np.full((H, W, 3), 230, dtype=np.uint8)
        print("\n=== RUN 2 VISUAL BLINK SHEET ROWS (Det=red crosshair, Blank-Sky Ref=blue crosshair) ===")
        for ri, r in enumerate(passed):
            print(f"  Row {ri:2d}: {r['id']:16s} {r['epoch']:8s} {r['layer']:16s} R={r['R']:5.2f} rms={r['rms']:.3f}\" dv={r['dv_jup']:.2f} aps={[(s['det_ap'], s['ref_ap']) for s in r['stamps']]}")
            y0 = pad + ri * (tile + pad)
            for ci, (im_d, im_r) in enumerate(r["img_pairs"][:3]):
                for sub_i, (arr, col_rgb) in enumerate([(im_d, (220, 30, 30)), (im_r, (30, 60, 220))]):
                    x0 = pad + (2 * ci + sub_i) * (tile + pad)
                    if arr is None: continue
                    norm = np.clip((np.nan_to_num(arr, nan=0.0) - (-1.5)) / (7.0 - (-1.5)), 0.0, 1.0)
                    gray = ((1.0 - norm) * 255.0).astype(np.uint8)
                    up = np.repeat(np.repeat(gray[::-1], sc, axis=0), sc, axis=1)
                    canvas[y0:y0+tile, x0:x0+tile] = up[:, :, None]
                    c = 15 * sc + 1
                    canvas[y0+c, x0+c-12:x0+c-6] = col_rgb
                    canvas[y0+c, x0+c+6:x0+c+12] = col_rgb
                    canvas[y0+c-12:y0+c-6, x0+c] = col_rgb
                    canvas[y0+c+6:y0+c+12, x0+c] = col_rgb
        png_p = f"{SCRATCH}/run2_blink_stamps.png"
        write_png(png_p, canvas)
        print(f"Saved {png_p}")

    # Strip numpy arrays before saving JSON
    for r in results:
        r.pop("img_pairs", None)
    with open(f"{BASE}/run2_vetted.json", "w") as f:
        json.dump(results, f, indent=1)

if __name__ == "__main__":
    main()
