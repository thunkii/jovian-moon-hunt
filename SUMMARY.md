# Jovian Irregular Moon Hunt — Technical Summary

This repository packages the code, archival search pipelines, N-body orbit fitter, astrometry deliverables, fitted orbital elements, and interactive 3D orbital explorer from an archival hunt for faint, unpublished irregular moons of Jupiter across 2001–2024 telescope datasets (primarily 2002–2003 Subaru Suprime-Cam `T09` and 2003 CFHT MegaPrime `T14`, extended with multi-year archival recoveries through 2024).

---

## 1. Repository Layout

```text
jovian-moon-hunt/
├── jovian_moons/               # Portable core Python library
│   ├── config.py               # Path configuration (JOVIAN_HUNT_ROOT / JOVIAN_HUNT_WORK)
│   ├── mpc.py                  # Fixed-column MPC 80-col parser/formatter & opposition splitter
│   ├── ephemeris.py            # JPL Horizons SSB vector & known-moon fetcher + MPC ObsCodes
│   ├── dynamics.py             # 25-yr N-body Jovicentric propagator (DOP853), RK4 grid, LM & LOV linker
│   ├── imaging.py              # Subaru TPV WCS fix, SEP extraction, Gaia DR3 lock, CADC SODA & shift-and-stack
│   ├── subaru*.py              # Mosaic extraction, blind tracklet search and review replay
│   ├── cfht_followup.py        # Reviewed SODA triplet remeasurement
│   └── photometry.py           # IAU H-G absolute magnitude (H_V) estimator
├── pipelines/                  # Clean, runnable CLI scripts for each stage
│   ├── 01_fetch_ephemerides.py     # Fetch 2001–2026 Horizons vectors, MPC codes & 115 known moons
│   ├── 02_cfht_tracklet_search.py  # CADC CFHT 2003 TAP query & triplet moving-tracklet search
│   ├── 03_subaru_blind_search.py   # Blind T09 search, optional T09/T14 review replay & comparison
│   ├── 04_jmrd_t09_cfht_recovery.py# Targeted N-body ephemeris prediction, CADC SODA cutout & SkyBoT check
│   ├── 05_fit_orbits.py            # Full N-body orbit determination for all >=14d moons
│   └── 06_build_3d_viewer.py       # Generates standalone interactive HTML5 3D orbital explorer
├── data/
│   ├── astrometry/             # MPC80 astrometry deliverables, and ADES astrometry as submitted to MPC
│   ├── orbits/                 # Fitted JMRD orbits (JSON/CSV), 115 known moons, MPC ObsCodes
│   ├── survey/                 # Gaia calibration subsets and review decisions
│   └── ephemeris/              # Horizons SSB state vectors and survey-specific Jupiter grids
├── viz/
│   ├── template_3d.html        # Pure-JS 3D perspective + 2D (a,i)/(a,e) viewer template
│   └── jupiter_jmrd_3d_orbits.html # Ready-to-open standalone 3D orbital explorer (132 moons)
├── legacy_scripts/             # Verbatim archived scripts from the live survey runs for provenance
├── acknowledgements.md         # Archival survey & telescope acknowledgements (Subaru, CFHT, DECam)
├── SUMMARY.md                  # This technical summary
└── REPLICATION.md              # Step-by-step offline & online replication guide
```

---

## 2. Overview of the Four Search & Orbit-Determination Phases

### Phase 1 — 2003 CFHT MegaPrime Hill-Sphere Tracklet & Shift-and-Stack Survey
- Queried public **CADC `CFHT` MegaPrime** calibrated exposures (`r.MP9601` and unfiltered early-Feb commissioning runs) covering Jupiter's Hill sphere (`R_H ≈ 53.1 Mkm`) in February–April 2003.
- Calibrated every exposure against **Gaia DR3** (correcting MegaCam's `~(-6", -1")` raw header WCS offset to `~0.05"` RMS), rejected stationary stars adaptively, and extracted 3-visit linear tracklets moving within `±3.2"/hr` of Jupiter's apparent velocity.
- Built a custom Jovicentric N-body orbit fitter (`DOP853`, Sun + Jupiter + Saturn + Uranus + Neptune) and CADC SODA shift-and-stack pipeline to link multi-night arcs across February–April 2003.

### Phase 2 — Auditing, Correcting & Extending Subaru (`T09`) `JMRD*` Candidates in CFHT (`T14`)
- Audited collaborator-supplied Subaru (`T09`) + CFHT (`T14`) astrometry, separating spurious late-Feb CFHT linkages from genuine bound orbits (recovering a CFHT extension for `JMRD258` that was later extended to a **29.9-day Carme-group arc** with a `2003-03-07` `T09` detection, confirming `JMRD250`'s Carme-group solution, and promoting **`JMRD263`** to a **19.0-day, 13-obs Ananke-group** one-opposition orbit with Feb 12 & Feb 24 `T14` recoveries).
- Searched **26 Subaru-only (`T09`)** faint (`r = 23.7–24.7`) candidates in early-February CFHT commissioning data (`2003-02-06` unfiltered `150 s`, `2003-02-08`, and `2003-02-12`) via Gaia-locked CADC SODA shift-and-stack, yielding **8 Tier 1–2 linkages** (`JMRD237`, `JMRD239`, `JMRD231`, `JMRD251`, `JMRD243`, `JMRD230`, `JMRD222`, `JMRD241`; with rejected Feb 6 `T14` positions on `JMRD237`/`JMRD239` pruned after human review), **4 tentative Tier 3 candidates**, and flagging `JMRD225` as unbound (`v_rel ≈ 2.3 km/s > v_esc`).
- Targeted recovery of **`JMRD252`** in `2003-02-25` CFHT (`Sheppard 0225_8`) and extension to `2003-03-25`/`27` (`mar25ut502`, `mar27ut702`) expanded its 2003 arc from 2.9 days to **13 observations over 49.9 days** (`a = 23.164 Mkm, i = 163.55°`), which directly enabled a full **18.6-year multi-opposition recovery** across 2009 (`T14`), 2016 (`T09`), and 2021 (`568`) (**27 observations, 6,788.0 d, `0.255"` 2D / `0.180"` 1D RMS**).

### Phase 3 — Independent Blind Subaru Suprime-Cam (2002–2003) Search
- Conducted a **100% blind archival search** (ignoring all prior `JMRD*` detections) on **161 calibrated Subaru Suprime-Cam mosaics** (`SUPA*p.fits.fz`, Jan 2002 & Feb–Mar 2003) fetched from public **CADC `SUBARUCADC`** (bypassing SMOKA downtime). Full step-by-step replication commands (`--query-cadc` → `--fetch-known-ephem` → `--extract-all` → `--search --vet-skybot` → optional `--replay-review` → `--crossmatch`) are documented in `REPLICATION.md` and implemented in `pipelines/03_subaru_blind_search.py`.
- Key pipeline fixes unlocked high recall:
  1. **WCS `TPV` repair**: Stripping legacy Subaru `PC001001..PC002002` and `CDELT1/2` header keywords before initializing `astropy.wcs.WCS` restores `~0.03"` Gaia DR3 astrometry across all 10 CCDs.
  2. **`PHOTZP=0` CCD repair**: Three Feb 5 CCDs lacked valid header zeropoints; falling back to per-exposure median zeropoints recovered 8,363 sources and upgraded `S03B007` (`JMRD261`) to an 11-obs, 19.0-day Carme-group orbit.
  3. **Multi-layer `L1–L5` search + visual & SkyBoT vetting**: The original runs reported **34 known-moon track recoveries** (including repeat detections). The archive preserves **18 blind candidates** regardless of subsequent human classification (`data/astrometry/subaru_blind_all.txt`), with **12/18 matching `jmrd_all_combined.txt` within `0.01"–0.23"`** upon post-discovery cross-matching (`S02B002=JMRD204`, `S02B003=JMRD214`, `S03B001=JMRD233`, `S03B002=JMRD236`, `S03B004=JMRD258`, `S03B005=JMRD231`, `S03B007=JMRD261`, `S03B008=JMRD251`, `S03B010=JMRD242`, `S03B011=JMRD227`, `S03B012=JMRD224`, `S03B014=JMRD256`), plus 3 known-moon precoveries/recoveries (`S02B001=S/2017 J 2`, `S03B003=S/2021 J 2`, `S03B009=Jupiter LXVI`) and 3 human-rejected leads (`S03B006` and `S03B013` imaging artifacts, `S03B015` likely asteroid).

### Phase 4 — Full 25-Year N-Body Orbits & 3D Visualization
- Extended the N-body integrator across **2001–2026** (`data/ephemeris/vec0126_ssb.npz`) with exact leap-second UTC→TDB conversions and MPC geocentric parallax for all contributing observatory codes (`568`, `T09`, `T14`, `W84`).
- Fitted all **17 `JMRD*` moons** in `data/astrometry/jmrd_all_combined.txt` with observational arcs **≥ 14 days** (**8 multi-year secured** spanning 2001–2024 and **9 single-opposition 2003** spanning 19–30 days), confirming zero matches against the 115 known moons of Jupiter.
- Built the self-contained HTML5 `<canvas>` 3D orbital explorer (`viz/jupiter_jmrd_3d_orbits.html`) displaying all **17 `≥14-day` JMRD moons** alongside **115 known Jovian moons** (4 Galileans, 4 inner regular, 107 irregulars from JPL Horizons) with interactive orbit/pan/zoom, animated Keplerian motion, family toggles, and a synchronized 2D `(a, i)` & `(a, e)` view.

---

## 3. Fitted Orbits for All 17 `≥ 14-Day` JMRD Moons

Osculating J2000 ecliptic Jovicentric elements at common epoch **`2025-01-01 00:00 TDB`** (`data/orbits/jmrd_17_orbits.csv`). Multi-year orbits (`8` moons, `14.1–22.9 yr`) are N-body propagated directly to `2025-01-01`; 2003 single-opposition orbits (`9` moons, `19–30 d`) retain their 2003 osculating `(a, e, i, Ω, ω)` with mean anomaly `M` advanced to `2025-01-01`.

| Designation | Arc (d) | Obs | 2D RMS | 1D RMS | `a` (Mkm) | `e` | `i` (°) | `P` (d) | `H_V` | Family | Date Span |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `JMRD253` | 8363.3 | 23 | 0.271" | 0.192" | 24.324 | 0.197 | 165.08 | 775.0 | 18.09 | Carme | 2002-01–2024-12 |
| `JMRD261` | 7537.0 | 19 | 0.228" | 0.161" | 23.803 | 0.309 | 164.18 | 750.2 | 17.27 | Carme | 2002-01–2022-08 |
| `JMRD238` | 7210.0 | 21 | 0.270" | 0.191" | 24.567 | 0.191 | 166.80 | 786.6 | 17.14 | Carme | 2001-12–2021-09 |
| `JMRD234` | 7179.2 | 18 | 0.109" | 0.077" | 23.700 | 0.209 | 164.22 | 745.4 | 17.32 | Carme | 2002-01–2021-09 |
| `JMRD252` | 6788.0 | 27 | 0.255" | 0.180" | 23.970 | 0.161 | 164.50 | 758.1 | 17.16 | Carme | 2003-02–2021-09 |
| `JMRD236` | 5965.9 | 33 | 0.342" | 0.242" | 22.706 | 0.223 | 162.50 | 699.0 | 17.06 | Carme | 2002-01–2018-05 |
| `JMRD227` | 5139.4 | 21 | 0.185" | 0.131" | 23.071 | 0.206 | 165.84 | 715.9 | 16.98 | Carme | 2002-01–2016-02 |
| `JMRD226` | 5133.2 | 26 | 0.192" | 0.136" | 24.574 | 0.274 | 166.97 | 787.0 | 16.97 | Carme | 2003-02–2017-02 |
| `JMRD258` | 29.9 | 11 | 0.160" | 0.113" | 22.594 | 0.257 | 166.76 | 693.8 | 16.66 | Carme | 2003-02–2003-03 |
| `JMRD235` | 29.8 | 10 | 0.239" | 0.169" | 23.130 | 0.197 | 163.86 | 718.7 | 17.57 | Carme | 2003-02–2003-03 |
| `JMRD223` | 29.8 | 14 | 0.205" | 0.145" | 11.941 | 0.275 | 29.64 | 266.6 | 16.97 | Himalia | 2003-02–2003-03 |
| `JMRD242` | 29.0 | 14 | 0.192" | 0.136" | 23.703 | 0.184 | 163.33 | 745.5 | 17.27 | Carme | 2003-02–2003-03 |
| `JMRD250` | 20.1 | 12 | 0.253" | 0.179" | 25.581 | 0.369 | 163.77 | 835.8 | 17.47 | Carme | 2003-02–2003-02 |
| `JMRD257` | 20.1 | 11 | 0.137" | 0.097" | 21.952 | 0.158 | 148.78 | 664.5 | 17.27 | Ananke | 2003-02–2003-02 |
| `JMRD256` | 20.0 | 10 | 0.127" | 0.090" | 20.910 | 0.203 | 146.82 | 617.7 | 17.17 | Ananke | 2003-02–2003-02 |
| `JMRD233` | 19.1 | 11 | 0.118" | 0.083" | 23.482 | 0.264 | 165.19 | 735.1 | 17.37 | Carme | 2003-02–2003-02 |
| `JMRD263` | 19.0 | 13 | 0.223" | 0.158" | 20.534 | 0.410 | 152.23 | 601.1 | 17.37 | Ananke | 2003-02–2003-02 |

**Family breakdown (17 moons):** 13 Carme, 3 Ananke (`JMRD257`, `JMRD256`, `JMRD263`), 1 Himalia (`JMRD223`).
