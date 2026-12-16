import os
import json
import time
import ssl
import certifi
import urllib.request
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

BASE = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003/subaru_blind"
STAMP_DIR = os.path.join(BASE, "stamps")
os.makedirs(STAMP_DIR, exist_ok=True)
SSL_CTX = ssl.create_default_context(cafile=certifi.where())

def query_skybot(mjd, ra, dec, radius_arcsec=60.0):
    jd = mjd + 2400000.5
    url = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?" + urllib.parse.urlencode({
        "-ep": f"{jd:.6f}",
        "-ra": f"{ra:.6f}",
        "-dec": f"{dec:.6f}",
        "-rd": f"{radius_arcsec/3600.0:.5f}",
        "-mime": "text",
        "-output": "basic",
        "-loc": "568",
        "-tscale": "UTC",
    })
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=25, context=SSL_CTX) as resp:
                txt = resp.read().decode("utf-8", errors="ignore").strip()
            hits = []
            for ln in txt.splitlines():
                if not ln or ln.startswith("#") or ln.startswith("Flag"):
                    continue
                p = [x.strip() for x in ln.split("|")]
                if len(p) >= 8:
                    # Num | Name | RA | Dec | Class | Mv | Err | d (arcsec) ...
                    try:
                        sep = float(p[7])
                    except ValueError:
                        sep = 999.0
                    hits.append({"num": p[0], "name": p[1], "cls": p[4], "mv": p[5], "sep_arcsec": sep})
            hits.sort(key=lambda x: x["sep_arcsec"])
            return hits
        except Exception as e:
            if "nodename nor servname" in str(e):
                raise
            time.sleep(1.5)
    return []

def fetch_subaru_stamp(obs_id, ra, dec, radius_deg=0.0022):
    """Fetch a tiny ~16\"x16\" CADC SODA cutout around (ra, dec) from SUBARUCADC calib_level=2."""
    url = (
        f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?"
        f"ID=cadc:SUBARUCADC/{obs_id}p.fits.fz&CIRCLE={ra:.6f}+{dec:.6f}+{radius_deg:.5f}"
    )
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as resp:
                raw = resp.read()
            if raw[:6] == b"SIMPLE":
                return raw
        except Exception as e:
            if "nodename nor servname" in str(e):
                raise
            time.sleep(1.0)
    return None

def score_stamp_fits(raw_bytes, ra, dec):
    """Compute quantitative point-source quality from a SODA FITS cutout."""
    from io import BytesIO
    with fits.open(BytesIO(raw_bytes)) as hdul:
        img = None
        hdr = None
        for h in hdul:
            if h.data is not None and h.data.ndim == 2 and h.data.size > 100:
                img = np.asarray(h.data, dtype=np.float64)
                hdr = h.header
                break
        if img is None:
            return {"ok": False, "reason": "no_img"}
        ny, nx = img.shape
        # Estimate pixel location of (ra, dec)
        cx, cy = nx / 2.0, ny / 2.0
        try:
            h2 = hdr.copy()
            for k in ("PC001001", "PC001002", "PC002001", "PC002002", "CDELT1", "CDELT2"):
                if k in h2: del h2[k]
            if "PV1_0" in h2 or "PV1_1" in h2:
                h2["CTYPE1"] = "RA---TPV"; h2["CTYPE2"] = "DEC--TPV"
            w = WCS(h2)
            px, py = w.all_world2pix([ra], [dec], 0)
            if 4 <= px[0] <= nx - 5 and 4 <= py[0] <= ny - 5:
                cx, cy = float(px[0]), float(py[0])
        except Exception:
            pass

        yy, xx = np.mgrid[:ny, :nx]
        rr = np.hypot(xx - cx, yy - cy)
        ann = (rr >= 10.0) & (rr <= 22.0) & np.isfinite(img) & (img != 0)
        if np.sum(ann) < 30:
            ann = (rr >= 8.0) & np.isfinite(img) & (img != 0)
        vals = img[ann]
        med = float(np.median(vals))
        mad = float(1.4826 * np.median(np.abs(vals - med)))
        if mad <= 0:
            return {"ok": False, "reason": "zero_mad"}
        sub = img - med
        # Local peak within 4 pix of center
        core = rr <= 4.0
        if not np.any(core & np.isfinite(sub)):
            return {"ok": False, "reason": "nan_core"}
        c_sub = np.where(core & np.isfinite(sub), sub, -1e9)
        py_m, px_m = np.unravel_index(np.argmax(c_sub), c_sub.shape)
        peak = float(c_sub[py_m, px_m])
        peak_snr = peak / mad
        # Aperture flux r<=3.5 pix
        rr2 = np.hypot(xx - px_m, yy - py_m)
        ap = (rr2 <= 3.5) & np.isfinite(sub)
        ap_flux = float(np.sum(sub[ap]))
        ap_snr = ap_flux / (mad * np.sqrt(max(1, np.sum(ap))))
        # Check for halo/gradient/bleed: fraction of annulus pixels > 5*mad, and peak concentration
        bright_ann_frac = float(np.mean(sub[ann] > 5.0 * mad))
        # Concentration: flux in r<=2.0 / flux in r<=5.0 (point sources ~0.4-0.85; diffuse halo knots <0.35; CR >0.92)
        f2 = float(np.sum(sub[(rr2 <= 2.0) & np.isfinite(sub)]))
        f5 = float(np.sum(sub[(rr2 <= 5.0) & np.isfinite(sub)]))
        conc = f2 / max(f5, 1e-6) if f5 > 0 else 0.0
        # Background uniformity across 4 quadrants of annulus (detects bright star halo gradient!)
        q_meds = []
        for sx in (-1, 1):
            for sy in (-1, 1):
                qm = ann & ((xx - cx) * sx > 0) & ((yy - cy) * sy > 0)
                if np.sum(qm) >= 5:
                    q_meds.append(float(np.median(sub[qm])))
        grad_sigma = (max(q_meds) - min(q_meds)) / mad if len(q_meds) == 4 else 0.0
        is_clean_psf = (peak_snr >= 3.2) and (ap_snr >= 4.0) and (0.28 <= conc <= 0.92) and (bright_ann_frac < 0.25) and (grad_sigma < 4.5)
        return {
            "ok": True,
            "peak_snr": round(peak_snr, 2),
            "ap_snr": round(ap_snr, 2),
            "conc": round(conc, 3),
            "bright_ann": round(bright_ann_frac, 3),
            "grad_sig": round(grad_sigma, 2),
            "clean": bool(is_clean_psf),
            "img": sub[max(0, int(cy)-15):min(ny, int(cy)+16), max(0, int(cx)-15):min(nx, int(cx)+16)].astype(np.float32),
            "mad": mad,
        }

def vet_one(t):
    hits = query_skybot(t["mjd_mid"], t["ra_mid"], t["dec_mid"], radius_arcsec=45.0)
    skybot_match = hits[0] if hits and hits[0]["sep_arcsec"] <= 20.0 else None
    stamp_res = []
    # Fetch SODA stamps for up to 5 detections if NOT a known SkyBoT object
    if skybot_match is None:
        imgs = []
        for d in t["dets"][:5]:
            raw = fetch_subaru_stamp(d["obs_id"], d["ra"], d["dec"])
            if raw is not None:
                sc = score_stamp_fits(raw, d["ra"], d["dec"])
                im = sc.pop("img", None)
                mad = sc.pop("mad", 1.0)
                if im is not None and im.shape == (31, 31):
                    imgs.append(im / max(mad, 1e-6))
                stamp_res.append({"obs_id": d["obs_id"], **sc})
            else:
                stamp_res.append({"obs_id": d["obs_id"], "ok": False, "clean": False})
        if imgs:
            np.save(os.path.join(STAMP_DIR, f"{t['id']}.npy"), np.stack(imgs))
    n_clean = sum(1 for s in stamp_res if s.get("clean"))
    n_tot = len(stamp_res)
    return {
        "id": t["id"],
        "epoch": t["epoch"],
        "layer": t["layer"],
        "n_dets": len(t["dets"]),
        "n_nights": t["n_nights"],
        "mag_med": round(t["mag_med"], 2),
        "snr_med": round(t["snr_med"], 1),
        "rms_2n": round(t["rms_2n"], 3),
        "dv_jup": round(t["dv_jup"], 2),
        "sep_jup_deg": round(t["sep_jup_deg"], 2),
        "ra_mid": round(t["ra_mid"], 5),
        "dec_mid": round(t["dec_mid"], 5),
        "skybot": skybot_match,
        "stamps_clean": f"{n_clean}/{n_tot}",
        "stamps_pass": bool(skybot_match is None and n_tot > 0 and n_clean >= max(2, n_tot - 1)),
        "stamp_details": stamp_res,
    }

def main():
    with open(os.path.join(BASE, "subaru_tracklets.json")) as f:
        trks = json.load(f)
    cands = [t for t in trks if t["known_moon"] is None and (t["layer"].startswith("A_") or (len(t["dets"]) >= 4 and t["n_nights"] >= 2))]
    print(f"Vetting {len(cands)} Tier-A unknown blind Subaru candidates (SkyBoT + SODA PSF stamps)...", flush=True)
    results = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(vet_one, c) for c in cands]
        for f in as_completed(futs):
            results.append(f.result())

    results.sort(key=lambda r: (r["epoch"], not r["stamps_pass"], r["skybot"] is not None, -r["n_nights"], -r["n_dets"], r["rms_2n"]))
    out_p = os.path.join(BASE, "tierA_vetted.json")
    with open(out_p, "w") as f:
        json.dump(results, f, indent=1)

    for ep in ("2003_Mar", "2003_Feb", "2002_Jan"):
        sub = [r for r in results if r["epoch"] == ep]
        sb = [r for r in sub if r["skybot"] is not None]
        real = [r for r in sub if r["stamps_pass"]]
        art = [r for r in sub if r["skybot"] is None and not r["stamps_pass"]]
        print(f"\n=== {ep}: {len(real)} VERIFIED UNKNOWN POINT SOURCES | {len(sb)} SkyBoT asteroids/moons | {len(art)} artifacts/halos ===")
        for r in real:
            med_grad = np.median([s.get("grad_sig", 0) for s in r["stamp_details"] if s.get("ok")])
            med_conc = np.median([s.get("conc", 0) for s in r["stamp_details"] if s.get("ok")])
            print(f"  [REAL] {r['id']:16s} n={r['n_dets']}({r['n_nights']}n) R={r['mag_med']:5.2f} snr={r['snr_med']:5.1f} rms={r['rms_2n']:.3f}\" dv={r['dv_jup']:.2f} stamps={r['stamps_clean']} conc={med_conc:.2f} grad={med_grad:.1f} {r['layer']}")
        for r in sb:
            s = r["skybot"]
            print(f"  [SKYBOT] {r['id']:16s} -> {s['num']} {s['name']} ({s['cls']}, V={s['mv']}, sep={s['sep_arcsec']:.1f}\") R={r['mag_med']:5.2f}")
        for r in art:
            print(f"  [ART ] {r['id']:16s} n={r['n_dets']}({r['n_nights']}n) R={r['mag_med']:5.2f} rms={r['rms_2n']:.3f}\" stamps={r['stamps_clean']} {r['layer']}")

if __name__ == "__main__":
    main()
