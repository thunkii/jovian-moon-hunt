import os
import csv
import json
import time
import ssl
import warnings
import urllib.request
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")

BASE_DIR = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003/subaru_blind"
CAT_DIR = os.path.join(BASE_DIR, "catalogs")
TMP_DIR = os.path.join(BASE_DIR, "tmp_fits")
os.makedirs(CAT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

KERNEL_3x3 = np.array([[1.0, 2.0, 1.0],
                       [2.0, 4.0, 2.0],
                       [1.0, 2.0, 1.0]], dtype=np.float32)

def clean_wcs(hdr):
    h = hdr.copy()
    for k in ("PC001001", "PC001002", "PC002001", "PC002002", "CDELT1", "CDELT2"):
        if k in h:
            del h[k]
    if "PV1_0" in h or "PV1_1" in h:
        h["CTYPE1"] = "RA---TPV"
        h["CTYPE2"] = "DEC--TPV"
    return WCS(h)

def download_frame(obs_id):
    out_path = os.path.join(TMP_DIR, f"{obs_id}p.fits.fz")
    url = f"https://cadc-west-01.canfar.net/raven/files/cadc:SUBARUCADC/{obs_id}p.fits.fz"
    ctx = ssl.create_default_context()
    last_err = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=180, context=ctx) as resp, open(out_path, "wb") as f:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    f.write(chunk)
            if os.path.getsize(out_path) > 100000:
                return out_path
        except Exception as e:
            last_err = e
            if "nodename nor servname" in str(e):
                raise RuntimeError(f"Network unavailable ({obs_id}): {e}")
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed download {obs_id}: {last_err}")

def extract_fits(obs_id, epoch, target, fits_path):
    """Extract all 10 CCDs with SEP + windowed centroids + cleaned TPV WCS + aperture-corrected R mag."""
    ras_all, decs_all, mags_all, snrs_all = [], [], [], []
    r50s_all, elongs_all, peaks_all, ccds_all, xs_all, ys_all = [], [], [], [], [], []
    ccd_bboxes = []
    fwhm_samples = []
    zps = []
    mjd_str = mjd_end = exptime = None
    filt = "R"

    with fits.open(fits_path, memmap=False) as hdul:
        for idx in range(1, len(hdul)):
            h = hdul[idx]
            if h.data is None:
                continue
            hdr = h.header
            if mjd_str is None:
                mjd_str = float(hdr.get("MJD-STR", hdr.get("MJD", 0.0)))
                mjd_end = float(hdr.get("MJD-END", mjd_str + float(hdr.get("EXPTIME", 0.0)) / 86400.0))
                exptime = float(hdr.get("EXPTIME", 0.0))
                filt = str(hdr.get("FILTER01", hdr.get("FILTER", "W-C-RC"))).strip()

            data = np.ascontiguousarray(h.data, dtype=np.float32)
            ny, nx = data.shape
            mask = (~np.isfinite(data)) | (data == 0.0)
            if np.mean(mask) > 0.95:
                continue
            data_clean = np.where(mask, 0.0, data)

            try:
                bkg = sep.Background(data_clean, mask=mask, bw=64, bh=64, fw=3, fh=3)
                sub = data_clean - bkg.back()
                rms = float(bkg.globalrms)
                if not np.isfinite(rms) or rms <= 0:
                    continue
                sep.set_extract_pixstack(600000)
                objs = sep.extract(
                    sub, 2.0, err=rms, mask=mask,
                    minarea=4, filter_kernel=KERNEL_3x3,
                    deblend_nthresh=32, deblend_cont=0.005
                )
            except Exception:
                continue

            if len(objs) == 0:
                continue

            # Exclude border 5 pixels
            x0 = objs["x"]
            y0 = objs["y"]
            inb = (x0 > 5) & (x0 < nx - 6) & (y0 > 5) & (y0 < ny - 6)
            objs = objs[inb]
            if len(objs) == 0:
                continue

            # Aperture photometry: r=3.5 pix (0.7") for SNR, r=7.0 pix (1.4") for apcorr
            x = objs["x"].astype(np.float64)
            y = objs["y"].astype(np.float64)
            flux35, ferr35, flag35 = sep.sum_circle(sub, x, y, 3.5, err=rms, mask=mask, gain=2.5)
            flux70, _, flag70 = sep.sum_circle(sub, x, y, 7.0, err=rms, mask=mask, gain=2.5)
            snr = np.where(ferr35 > 0, flux35 / ferr35, 0.0)
            peak = objs["peak"].astype(np.float64)
            # Basic cosmic-ray & noise filter (keep faint >= 3.5 sigma)
            keep = (flux35 > 0) & (snr >= 3.5) & ((peak / np.maximum(flux35, 1e-6)) < 0.65)
            if not np.any(keep):
                continue

            objs = objs[keep]
            x = x[keep]; y = y[keep]
            flux35 = flux35[keep]; flux70 = flux70[keep]
            snr = snr[keep]; peak = peak[keep]
            flag70 = flag70[keep]

            # Half-light radius r50 (in pixels)
            r50, _ = sep.flux_radius(sub, x, y, np.full(len(x), 8.0), 0.5, normflux=np.maximum(flux70, flux35))
            # Reject extreme hot pixels / single-pixel CRs (r50 < 0.75 pix)
            keep2 = np.isfinite(r50) & (r50 >= 0.75)
            if not np.any(keep2):
                continue
            objs = objs[keep2]; x = x[keep2]; y = y[keep2]
            flux35 = flux35[keep2]; flux70 = flux70[keep2]
            snr = snr[keep2]; peak = peak[keep2]; r50 = r50[keep2]; flag70 = flag70[keep2]

            # Refined windowed centroids
            xw, yw, wflag = sep.winpos(sub, x, y, np.clip(r50, 1.0, 3.0))
            good_w = (wflag == 0) & np.isfinite(xw) & np.isfinite(yw) & (np.hypot(xw - x, yw - y) < 2.0)
            xc = np.where(good_w, xw, x)
            yc = np.where(good_w, yw, y)

            # Aperture correction from bright unsaturated stars on this CCD
            ap_sel = (snr > 25) & (snr < 400) & (peak < 22000) & (flag70 == 0) & (flux70 > flux35) & (r50 > 1.0) & (r50 < 4.5)
            if np.sum(ap_sel) >= 5:
                apcorr = float(np.median(2.5 * np.log10(flux70[ap_sel] / flux35[ap_sel])))
                apcorr = float(np.clip(apcorr, 0.0, 1.0))
                fwhm_samples.append(float(np.median(2.0 * r50[ap_sel]) * 0.20))
            else:
                apcorr = 0.20

            zp = float(hdr.get("PHOTZP", 33.0))
            zps.append(zp)
            mag = -2.5 * np.log10(flux35) + zp - apcorr

            # World coordinates via cleaned TPV WCS
            try:
                w = clean_wcs(hdr)
                ra, dec = w.all_pix2world(xc, yc, 0)
                cra, cdec = w.all_pix2world([0, nx - 1, nx - 1, 0], [0, 0, ny - 1, ny - 1], 0)
            except Exception:
                continue

            if not (np.all(np.isfinite(ra)) and np.all(np.isfinite(dec))):
                ok = np.isfinite(ra) & np.isfinite(dec)
                ra, dec, mag, snr, r50, peak, xc, yc = ra[ok], dec[ok], mag[ok], snr[ok], r50[ok], peak[ok], xc[ok], yc[ok]
                objs = objs[ok]

            elong = objs["a"] / np.maximum(objs["b"], 0.3)

            ccd_bboxes.append([
                int(idx),
                float(np.min(cra)), float(np.max(cra)),
                float(np.min(cdec)), float(np.max(cdec))
            ])

            ras_all.append(ra.astype(np.float64))
            decs_all.append(dec.astype(np.float64))
            mags_all.append(mag.astype(np.float32))
            snrs_all.append(snr.astype(np.float32))
            r50s_all.append(r50.astype(np.float32))
            elongs_all.append(elong.astype(np.float32))
            peaks_all.append(peak.astype(np.float32))
            ccds_all.append(np.full(len(ra), idx, dtype=np.int16))
            xs_all.append(xc.astype(np.float32))
            ys_all.append(yc.astype(np.float32))

    if not ras_all:
        raise RuntimeError(f"No sources extracted from {obs_id}")

    ra_cat = np.concatenate(ras_all)
    dec_cat = np.concatenate(decs_all)
    mjd_mid = 0.5 * (mjd_str + mjd_end)

    npz_path = os.path.join(CAT_DIR, f"{obs_id}.npz")
    np.savez_compressed(
        npz_path,
        ra=ra_cat,
        dec=dec_cat,
        mag=np.concatenate(mags_all),
        snr=np.concatenate(snrs_all),
        r50=np.concatenate(r50s_all),
        elong=np.concatenate(elongs_all),
        peak=np.concatenate(peaks_all),
        ccd=np.concatenate(ccds_all),
        x=np.concatenate(xs_all),
        y=np.concatenate(ys_all),
    )

    meta = {
        "obs_id": obs_id,
        "epoch": epoch,
        "target": target,
        "mjd_mid": mjd_mid,
        "mjd_str": mjd_str,
        "mjd_end": mjd_end,
        "exptime": exptime,
        "filter": filt,
        "ra_center": float(np.median(ra_cat)),
        "dec_center": float(np.median(dec_cat)),
        "ra_min": float(np.min(ra_cat)),
        "ra_max": float(np.max(ra_cat)),
        "dec_min": float(np.min(dec_cat)),
        "dec_max": float(np.max(dec_cat)),
        "n_src": int(len(ra_cat)),
        "fwhm_arcsec": float(np.median(fwhm_samples)) if fwhm_samples else 0.7,
        "zp_med": float(np.median(zps)) if zps else 33.0,
        "ccd_bboxes": ccd_bboxes,
    }
    meta_path = os.path.join(CAT_DIR, f"{obs_id}.json")
    with open(meta_path, "w") as f:
        json.dump(meta, f)
    return meta

def extract_and_cleanup(args):
    obs_id, epoch, target, fits_path = args
    try:
        meta = extract_fits(obs_id, epoch, target, fits_path)
        return ("OK", obs_id, meta)
    except Exception as e:
        return ("ERR", obs_id, str(e))
    finally:
        if os.path.exists(fits_path):
            try:
                os.remove(fits_path)
            except OSError:
                pass

def main():
    frames = []
    with open(os.path.join(BASE_DIR, "subaru_frames.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            frames.append((r["obs_id"], r["epoch"], r["target_name"]))

    todo = []
    done_metas = []
    for obs_id, epoch, target in frames:
        npz_p = os.path.join(CAT_DIR, f"{obs_id}.npz")
        meta_p = os.path.join(CAT_DIR, f"{obs_id}.json")
        if os.path.exists(npz_p) and os.path.exists(meta_p):
            with open(meta_p) as f:
                done_metas.append(json.load(f))
        else:
            todo.append((obs_id, epoch, target))

    print(f"Total frames: {len(frames)} | Already extracted: {len(done_metas)} | To process: {len(todo)}", flush=True)
    t_start = time.time()
    errors = []

    # Pipeline: 4 download threads feeding 6 extraction worker processes, bounded queue to keep disk < 1 GB
    if todo:
        with ThreadPoolExecutor(max_workers=4) as dl_pool, ProcessPoolExecutor(max_workers=6) as ext_pool:
            ext_futs = {}
            idx_next = 0
            in_flight_dl = {}

            def submit_dl():
                nonlocal idx_next
                while idx_next < len(todo) and (len(in_flight_dl) + len(ext_futs)) < 10:
                    obs_id, epoch, target = todo[idx_next]
                    idx_next += 1
                    fut = dl_pool.submit(download_frame, obs_id)
                    in_flight_dl[fut] = (obs_id, epoch, target)

            submit_dl()
            completed = 0
            while in_flight_dl or ext_futs:
                # Check finished downloads
                done_dl = [f for f in list(in_flight_dl) if f.done()]
                for fut in done_dl:
                    obs_id, epoch, target = in_flight_dl.pop(fut)
                    try:
                        fpath = fut.result()
                        ef = ext_pool.submit(extract_and_cleanup, (obs_id, epoch, target, fpath))
                        ext_futs[ef] = obs_id
                    except Exception as e:
                        errors.append((obs_id, f"DL: {e}"))
                        print(f"[ERR-DL] {obs_id}: {e}", flush=True)
                        if len(errors) >= 4 and len(done_metas) == 0:
                            raise SystemExit(1)

                # Check finished extractions
                done_ext = [f for f in list(ext_futs) if f.done()]
                for ef in done_ext:
                    obs_id = ext_futs.pop(ef)
                    status, oid, res = ef.result()
                    completed += 1
                    if status == "OK":
                        done_metas.append(res)
                        if completed % 10 == 0 or completed == len(todo):
                            el = time.time() - t_start
                            rate = completed / max(el, 1e-3)
                            eta = (len(todo) - completed) / max(rate, 1e-3)
                            print(f"[{completed:3d}/{len(todo)}] {oid} ({res['epoch']} {res['target']}) n={res['n_src']} fwhm={res['fwhm_arcsec']:.2f}\" | {el:.0f}s elapsed, ETA {eta:.0f}s", flush=True)
                    else:
                        errors.append((oid, f"EXT: {res}"))
                        print(f"[ERR-EXT] {oid}: {res}", flush=True)

                submit_dl()
                if not done_dl and not done_ext:
                    time.sleep(0.2)

    done_metas.sort(key=lambda m: m["mjd_mid"])
    index_path = os.path.join(BASE_DIR, "frame_index.json")
    with open(index_path, "w") as f:
        json.dump(done_metas, f, indent=1)
    print(f"\nDONE! Extracted {len(done_metas)}/{len(frames)} frames in {time.time()-t_start:.1f}s. Errors: {len(errors)}", flush=True)
    if errors:
        for e in errors:
            print("  ERROR:", e, flush=True)

if __name__ == "__main__":
    main()
