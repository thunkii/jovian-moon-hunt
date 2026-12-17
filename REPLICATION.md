# Replication Guide

This document explains how to reproduce the orbit fits, interactive 3D orbital visualization, and archival Subaru/CFHT image searches from scratch.

---

## 1. Environment Setup

Python **3.10+** is required. All scientific dependencies are pure PyPI packages (`numpy`, `scipy`, `astropy`, `sep`, `certifi`).

```bash
# Option A: uv (recommended)
uv venv .venv
source .venv/bin/activate
uv pip install -r requirements.txt

# Option B: standard venv + pip
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Optional environment variables (defaulting to the repository root and `./work`):
- `JOVIAN_HUNT_ROOT`: Override path to the repository root.
- `JOVIAN_HUNT_WORK`: Directory for temporary FITS downloads, catalogs, and CADC SODA cutouts (git-ignored).

---

## 2. Quick Offline Replication (Orbit Fitting & 3D Visualization)

The repository bundles `data/ephemeris/vec0126_ssb.npz` (468 KB, JPL Horizons 2001–2026 SSB state vectors), `data/orbits/mpc_obscodes.json`, and `data/orbits/known_moons_elements.json`, so you can verify the N-body orbit fitter and rebuild the 3D visualization completely offline.

### Fit a single moon (~2–60 seconds)
```bash
# 29.8-day single-opposition Himalia moon (JMRD223, ~2 seconds)
python pipelines/05_fit_orbits.py --target JMRD223

# 18.6-year multi-year Carme moon (JMRD252, 27 obs, 2003–2021)
python pipelines/05_fit_orbits.py --target JMRD252
```

### Fit all 17 `>= 14-day` JMRD moons (~6–10 minutes)
```bash
python pipelines/05_fit_orbits.py \
  --input data/astrometry/jmrd_all_combined.txt \
  --min-arc 14 \
  --out-json data/orbits/jmrd_17_orbits.json \
  --out-csv data/orbits/jmrd_17_orbits.csv
```

### Rebuild & open the interactive 3D orbital explorer (< 1 second)
```bash
python pipelines/06_build_3d_viewer.py
open viz/jupiter_jmrd_3d_orbits.html   # macOS (or open in any modern browser)
```
The output HTML (`viz/jupiter_jmrd_3d_orbits.html`) is completely self-contained (zero WebGL/Three.js CDN dependencies; uses Tailwind Play CDN for layout styling and pure HTML5 `<canvas>` 3D perspective rendering) and can be published directly via **GitHub Pages**.

---

## 3. Full Online Replication from Public Archives

All astronomical archives used in this project are **100% public** and require no credentials.

### Step 1 — Refresh JPL Horizons Ephemerides & Known Jovian Moons (~30 seconds)
```bash
python pipelines/01_fetch_ephemerides.py --force
```
This queries:
1. **JPL Horizons (`VECTORS`, `500@0`, ICRF)** for Sun (`10`), Earth (`399`, 2-day step), Jupiter (`599`, 5-day step), Saturn (`699`, 10-day step), Uranus (`799`, 20-day step), and Neptune (`899`, 20-day step) from `2001-11-01` to `2026-03-01`.
2. **Minor Planet Center (`ObsCodes.html`)** for topocentric geocentric parallax constants (`568`, `T09`, `T14`, `W84`).
3. **JPL Horizons (`ELEMENTS`, `500@599`, Ecliptic)** at epoch `2025-01-01` for all **115 bound known moons of Jupiter** (`501–505`, `514–516`, and irregulars through `S/2021 J 8`). Rate-limited HTTP 503 responses are automatically retried sequentially.

### Step 2 — Query Public CADC Archives (CFHT MegaPrime & Subaru Suprime-Cam)
```bash
# Query CADC TAP for 2003 Feb-Apr CFHT MegaPrime Jupiter fields
python pipelines/02_cfht_tracklet_search.py --query-cadc --out work/cfht_2003_frames.tsv

# Query CADC TAP for Jan 2002 & Feb-Mar 2003 Subaru Suprime-Cam Jupiter mosaics (SUBARUCADC)
python pipelines/03_subaru_blind_search.py --query-cadc --work-dir work/subaru_blind
```

### Step 3 — Download & Extract Subaru Suprime-Cam Mosaics (`SUPA*p.fits.fz`)
Because SMOKA can be offline, calibrated Suprime-Cam mosaics (`calib_level=2`, 10 CCDs per exposure) are downloaded directly from **CADC `SUBARUCADC`**:
```bash
# Example: download and extract one 10-CCD mosaic (~130 MB compressed)
python pipelines/03_subaru_blind_search.py --extract-obs SUPA0018418 --work-dir work/subaru_blind
```
Important domain-specific fixes handled automatically by `jovian_moons/imaging.py` and `03_subaru_blind_search.py`:
- **Legacy Subaru WCS repair**: `SUPA*p.fits.fz` headers include both legacy `PC001001..PC002002`/`CDELT` and `PV1_*`/`PV2_*` distortion terms. Stripping `PC00*` and `CDELT1/2` and setting `CTYPE1/2 = RA---TPV / DEC--TPV` restores `~0.03"` Gaia DR3 astrometry across all 10 CCDs.
- **`PHOTZP = 0` CCD repair**: Three Feb 5, 2003 CCDs (`SUPA0018431` CCD 6, `SUPA0018439` CCDs 3 & 6) carry `PHOTZP = 0.0`; falling back to the per-exposure median zeropoint recovers faint sources cleanly (e.g., `JMRD261`/`S03B007`).

### Step 4 — Targeted CFHT SODA Cutout Recovery & SkyBoT Vetting
To predict an object's sky position/rate from short-arc astrometry, fetch a calibrated CFHT MegaPrime cutout via **CADC SODA**, and check **IMCCE SkyBoT** for known asteroids:
```bash
python pipelines/04_jmrd_t09_cfht_recovery.py \
  --input data/astrometry/jmrd_252_extended.txt \
  --target JMRD252 \
  --mjd 52695.3602 \
  --stn T14 \
  --soda-pid 691633p \
  --soda-radius 180 \
  --check-skybot
```
Note on CFHT MegaPrime astrometry: Raw 2003 MegaCam headers carry a systematic `~(-6", -1")` astrometric offset relative to ICRS/Gaia DR3. Always lock each cutout against Gaia DR3 stars (`jovian_moons.imaging.lock_gaia_offset`) before shift-and-stacking or exporting MPC 80-column positions.

---

## 4. Full Survey Provenance (`legacy_scripts/`)

While `jovian_moons/` and `pipelines/` provide clean, portable, path-independent entry points, the exact multi-stage survey scripts used during the live hunt (including the full 161-frame Subaru `L1–L5` high-recall blind search, multi-epoch curved shift-and-stack recovery, and PNG blink-stamp generator) are preserved verbatim in `legacy_scripts/`:
- `legacy_scripts/cfht_survey/`: Original 2003 CFHT MegaPrime triplet extraction, Hill-sphere linking, and SODA stack recovery scripts.
- `legacy_scripts/jmrd_recovery/`: Subaru-to-CFHT audit and `JMRD252` Feb 25 / Mar 25–27 recovery scripts.
- `legacy_scripts/subaru_blind/`: End-to-end Run 1 (`step1`–`step6`) and Run 2 high-recall (`run2_high_recall.py`, `run2_cfht_soda_recover.py`, `run2_vet_stamps_and_skybot.py`) blind Subaru search scripts.

*(Note: scripts under `legacy_scripts/` reference original local scratch paths and are kept unmodified for historical provenance; use `pipelines/` and `jovian_moons/` for portable execution.)*

---

## 5. Verification Checklist

Run these quick smoke tests after cloning to confirm your environment works end-to-end:

```bash
# 1. Verify package imports and offline orbit fit on JMRD223 + JMRD252
python pipelines/05_fit_orbits.py --target JMRD223
python pipelines/05_fit_orbits.py --target JMRD252

# 2. Verify ephemeris prediction for JMRD252 on 2003-02-25
python pipelines/04_jmrd_t09_cfht_recovery.py --target JMRD252 --mjd 52695.3602

# 3. Rebuild the standalone 3D viewer from JSON
python pipelines/06_build_3d_viewer.py
```
