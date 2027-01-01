# Jovian Irregular Moon Hunt — Technical Summary

This repository packages the code, archival search pipelines, N-body orbit fitter, astrometry deliverables, fitted orbital elements, and interactive 3D orbital explorer from an archival hunt for faint, unpublished irregular moons of Jupiter across 2001–2026 telescope datasets (primarily 2002–2003 Subaru Suprime-Cam `T09` and 2003 CFHT MegaPrime `T14`, extended with multi-year archival recoveries through 2026).

---

## 1. Repository Layout

```text
jovian-moon-hunt/
├── jovian_moons/               # Portable core Python library
│   ├── config.py               # Path configuration (JOVIAN_HUNT_ROOT / JOVIAN_HUNT_WORK)
│   ├── mpc.py                  # Fixed-column MPC 80-col parser/formatter & opposition splitter
│   ├── ephemeris.py            # JPL Horizons SSB vector & known-moon fetcher + MPC ObsCodes
│   ├── dynamics.py             # Jovicentric propagation and single-opposition fits
│   ├── integration.py, linkage.py # RK4 range search and N-body correction
│   ├── imaging.py              # Subaru TPV WCS fix, SEP extraction, Gaia DR3 lock, CADC SODA & shift-and-stack
│   ├── subaru*.py              # Mosaic extraction, blind tracklet search and review replay
│   ├── cfht_followup.py        # Reviewed SODA triplet remeasurement
│   └── photometry.py           # IAU H-G absolute magnitude (H_V) estimator
├── pipelines/                  # Clean, runnable CLI scripts for each stage
│   ├── 01_fetch_ephemerides.py     # Fetch 2001–2026 Horizons vectors, MPC codes & 115 known moons
│   ├── 02_cfht_tracklet_search.py  # CADC CFHT 2003 TAP query & triplet moving-tracklet search
│   ├── 03_subaru_blind_search.py   # Blind T09 search, optional T09/T14 review replay & comparison
│   ├── 04_jmrd_t09_cfht_recovery.py# Targeted N-body ephemeris prediction, CADC SODA cutout & SkyBoT check
│   ├── 05_fit_orbits.py            # N-body fits for the curated JMRD catalog
│   └── 06_build_3d_viewer.py       # Generates standalone interactive HTML5 3D orbital explorer
├── data/
│   ├── astrometry/             # MPC80 astrometry deliverables, and ADES astrometry as submitted to MPC
│   ├── orbits/                 # Fitted JMRD orbits (JSON/CSV), 115 known moons, MPC ObsCodes
│   ├── survey/                 # Gaia calibration subsets and review decisions
│   └── ephemeris/              # Horizons SSB state vectors and survey-specific Jupiter grids
├── viz/
│   ├── template_3d.html        # Shared catalog, inspector, layers and 3D canvas
│   ├── orbital_atlas.js        # Interactive 2D polar plot, inlined by stage 6
│   └── jupiter_jmrd_3d_orbits.html # Ready-to-open standalone 3D orbital explorer (218 entries)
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
- Audited collaborator-supplied Subaru (`T09`) + CFHT (`T14`) astrometry, separating spurious late-Feb CFHT linkages from genuine bound orbits (recovering a CFHT extension for `JMRD258` that was later extended to a **29.9-day Carme-group arc** with a `2003-03-07` `T09` detection, confirming `JMRD250`'s Carme-group solution, and initially extending **`JMRD263`** to a **19.0-day, 13-obs Ananke-group** one-opposition orbit with Feb 12 & Feb 24 `T14` recoveries).
- Searched **26 Subaru-only (`T09`)** faint (`r = 23.7–24.7`) candidates in early-February CFHT commissioning data (`2003-02-06` unfiltered `150 s`, `2003-02-08`, and `2003-02-12`) via Gaia-locked CADC SODA shift-and-stack, yielding **8 Tier 1–2 linkages** (`JMRD237`, `JMRD239`, `JMRD231`, `JMRD251`, `JMRD243`, `JMRD230`, `JMRD222`, `JMRD241`; with rejected Feb 6 `T14` positions on `JMRD237`/`JMRD239` pruned after human review) and **4 tentative Tier 3 candidates**.
- Targeted recovery of **`JMRD252`** in `2003-02-25` CFHT (`Sheppard 0225_8`) and extension to `2003-03-25`/`27` (`mar25ut502`, `mar27ut702`) expanded its 2003 arc from 2.9 days to **13 observations over 49.9 days** (`a = 23.164 Mkm, i = 163.55°`), which directly enabled a full **18.6-year multi-opposition recovery** across 2009 (`T14`), 2016 (`T09`), and 2021 (`568`) (**27 observations, 6,788.0 d**).

### Phase 3 — Independent Blind Subaru Suprime-Cam (2002–2003) Search
- Conducted a **100% blind archival search** (ignoring all prior `JMRD*` detections) on **161 calibrated Subaru Suprime-Cam mosaics** (`SUPA*p.fits.fz`, Jan 2002 & Feb–Mar 2003) fetched from public **CADC `SUBARUCADC`** (bypassing SMOKA downtime). Full step-by-step replication commands (`--query-cadc` → `--fetch-known-ephem` → `--extract-all` → `--search --vet-skybot` → optional `--replay-review` → `--crossmatch`) are documented in `REPLICATION.md` and implemented in `pipelines/03_subaru_blind_search.py`.
- Key pipeline fixes unlocked high recall:
  1. **WCS `TPV` repair**: Stripping legacy Subaru `PC001001..PC002002` and `CDELT1/2` header keywords before initializing `astropy.wcs.WCS` restores `~0.03"` Gaia DR3 astrometry across all 10 CCDs.
  2. **`PHOTZP=0` CCD repair**: Three Feb 5 CCDs lacked valid header zeropoints; falling back to per-exposure median zeropoints recovered 8,363 sources and upgraded `S03B007` (`JMRD261`) to an 11-obs, 19.0-day Carme-group orbit.
  3. **Multi-layer `L1–L5` search + visual & SkyBoT vetting**: The original runs reported **34 known-moon track recoveries** (including repeat detections). The archive preserves **18 blind candidates** regardless of subsequent human classification (`data/astrometry/subaru_blind_all.mpc`), with **12/18 matching `jmrd_all_combined.mpc` within `0.01"–0.23"`** upon post-discovery cross-matching (`S02B002=JMRD204`, `S02B003=JMRD214`, `S03B001=JMRD233`, `S03B002=JMRD236`, `S03B004=JMRD258`, `S03B005=JMRD231`, `S03B007=JMRD261`, `S03B008=JMRD251`, `S03B010=JMRD242`, `S03B011=JMRD227`, `S03B012=JMRD224`, `S03B014=JMRD256`), plus 3 known-moon precoveries/recoveries (`S02B001=S/2017 J 2`, `S03B003=S/2021 J 2`, `S03B009=Jupiter LXVI`) and 3 human-rejected leads (`S03B006` and `S03B013` imaging artifacts, `S03B015` likely asteroid).

### Phase 4 — Multi-opposition fitting and 3D visualization

- Merged the [12 additional linkages](data/astrometry/additional_moon_links.mpc) (including the `JMRD252` extension) directly into the numerically ordered [combined MPC80 catalog](data/astrometry/jmrd_all_combined.mpc) (71 designations, 804 distinct lines; including `JMRD201`–`JMRD202`, the confirmed `JMRD204`, `JMRD210`, `JMRD227` with the 3 `2010-09-12` `J1wc1` `304` ITF lines, `JMRD234`, `JMRD238`, `JMRD257`, `JMRD263`, `JMRD301`, and `JMRD306` extensions, and the remaining `JMRD302`–`JMRD305`, `JMRD307` 2005 tracklets). The standalone linkage file remains alongside it for provenance and is deduplicated on load. The original submitted ADES and the historical survey tables are unchanged.
- On 31 December 2026, Eric Michael Magvas [independently recovered ten JMRD candidates](https://skydex.org/jupiter-twelve-moons-longer-paths) over 16–21 years, including `JMRDS49` and the pairs `JMRD206` = `JMRD251` and `JMRD216` = `JMRD304`. That brings the JMRD catalog to **34 multi-opposition and 3 single-opposition candidates**. The new positions are in [`jmrd_recoveries.mpc`](data/astrometry/jmrd_recoveries.mpc); the original submissions are unchanged. The joint fits include 48 ITF positions across nine of these JMRDs ([tracklet breakdown](SOURCES.md#8-eric-michael-magvas--two-skydex-reports-dec-31-2026)).
- The [ITF search](SOURCES.md#8-eric-michael-magvas--two-skydex-reports-dec-31-2026) contributed 230 positions across all 41 new candidates, alongside 454 Magvas positions. We use the matched tracklets in place of overlapping remeasurements; 39 candidates gained oppositions. The [crosswalk](catalog/TRACKLET_CROSSWALK.md) maps every `EMv` designation to its local name.
- Fitted 793 positions of 34 long-arc candidates over 16.3–24.0 years, plus 25 positions of three single-opposition candidates (818 total). The N-body fit uses Jupiter's system barycenter, solar and planetary tides, Jupiter's J2, and explicit analytical circular equatorial Galilean satellites in final refinement and `DOP853` propagation (orbit-averaged quadrupole only during coarse range search), with topocentric geometry for `269`, `304`, `568`, `807`, `T09`, `T14`, `T15` and `W84`.
- `JMRD204` is now a 5-opposition Carme-group recovery (23 positions, 2002–2026, 0.343″ RMS); `JMRD210` is a 7-opposition Carpo-group recovery (28 positions, 2002–2024, 0.226″ RMS, enabled by explicit Galilean perturbations); `JMRD257` is a 4-opposition Ananke-group (Hermippe subgroup) recovery (31 positions, 2003–2026, 0.230″ RMS); and `JMRD211` is recorded as an alias of `JMRD261`. `JMRD263` (Core Ananke subgroup) links 13 positions from 2003, two DECam positions from 2018, four Subaru HSC positions from 2021 Sep 5–6, and four Subaru positions from 2024 (23 positions, four oppositions, 0.213″ RMS). `JMRD301` is a 5-opposition Ananke-group (Euporie subgroup) recovery (20 positions, 2003–2024, 0.164″ RMS; 6 newly recovered `2003-02-24` CFHT `T14` positions + `2004-06-17` `T09` + `2005` `T09` + `2021` `568` + `2024` `T09`), and `JMRD306` is a 5-opposition Carme-group recovery (17 positions, 2005–2026, 0.252″ RMS; `2005` `T09` + `2016` `T09` + `2021` `304` + `2024` `T09` + `2026` `269`).
- Two lower-precision CFHT positions from 2001 Dec 11 are excluded from the `JMRD210` fit.
- `JMRD226` includes four Subaru `j2c041a` positions from 2024 Dec 2–3 (30 positions, five oppositions, 0.327″ RMS). The two nights show a residual offset; all four positions are retained. `JMRD241` includes four CFHT positions from 2003 Feb 6, three 2018 and two 2022 DECam measurements (26 positions, five oppositions, 0.275″ RMS).
- The [orbit viewer](viz/jupiter_jmrd_3d_orbits.html) shows the 37 fitted JMRDs alongside 115 known moons and 66 other candidates (218 total). The 3D animation and 2025 polar atlas share the same elements, colors and selection. For known moons, 28 extended-arc solutions (including 3 unreviewed archival extensions of `S/2017 J 7`, `S/2021 J 3`, and `S/2021 J 5` pending manual review) and two cleaned refits take precedence over Horizons. Animation is Keplerian, not a recovery ephemeris. The atlas also shows 1,000-year mean elements for 215 objects (all 115 known moons, 34 long-arc JMRDs, and 66 other candidates: 62 external + 4 project ITF/archival linkages), excluding only the three single-opposition JMRD candidates. See [replication notes](REPLICATION.md) for the data sources.

## 3. Fitted JMRD orbits

[Orbit CSV](data/orbits/jmrd_orbits.csv) · [Orbit JSON](data/orbits/jmrd_orbits.json) · [Designation register](data/orbits/jmrd_dispositions.csv)

| Disposition | Carme | Ananke | Himalia | Carpo | Pasiphae | Total |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Long-arc | 23 | 5 | 2 | 1 | 3 | 34 |
| Single-opposition | 3 | 0 | 0 | 0 | 0 | 3 |
| **Total** | **26** | **5** | **2** | **1** | **3** | **37** |

The fitted catalog excludes the 25 unresolved cases, the four aliases (`JMRD205` = `JMRD227`, `JMRD206` = `JMRD251`, `JMRD211` = `JMRD261`, `JMRD216` = `JMRD304`), four designations of three known moons (`JMRD213` = S/2011 J 4; `JMRD221` = `JMRD224` = S/2021 J 7; `JMRD265` = S/2021 J 8), and the three unbound objects (`JMRD219`, `JMRD220`, `JMRD225`). The [replication guide](REPLICATION.md) describes the fit and constraints.

In the December 2026 snapshot of the master catalog (42 Ananke-group moons; see [Family Summary](catalog/MEAN_ELEMENTS_1000YR.md#family-summary) for live counts), three subgroups are labeled via the `subgroup` field: **Euporie** (7 moons, `⟨i_jorb⟩ = 144.15°–145.67°`, including `JMRD256` and `JMRD301`), **Core Ananke** (23 moons, `⟨i_jorb⟩ = 147.3°–148.7°`, including `JMRD263` and `Iocaste`) and **Hermippe** (8 moons, `⟨i_jorb⟩ = 150.0°–150.9°`, including `JMRD257`, `j4c0371`, and `j4c1201`), leaving `j3135c1`, `JMRD251`, `Helike` and `S/2017 J 9` without a subgroup label.

### Long-arc candidates (34)

Jupiter-system barycentric osculating elements in the J2000 ecliptic at **2025-01-01 00:00 TDB**. `JMRD205` is an alias of `JMRD227` (three shared 2002 observations counted once) and `JMRD211` is an alias of `JMRD261`.

| Designation | Opp. | Arc (d) | Obs | 2D RMS | 1D RMS | `a` (Mkm) | `e` | `i` (°) | `P` (d) | `H_V` | Family | Date span |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `JMRD208` | 4 | 8776.9 | 19 | 0.192″ | 0.136″ | 23.772 | 0.3029 | 166.13 | 748.8 | 17.63 | Carme | 2002-01–2026-01 |
| `JMRD204` | 5 | 8776.9 | 23 | 0.343″ | 0.242″ | 22.344 | 0.3288 | 166.27 | 682.3 | 17.35 | Carme | 2002-01–2026-01 |
| `JMRD212` | 5 | 8776.9 | 19 | 0.297″ | 0.210″ | 22.173 | 0.3415 | 162.51 | 674.5 | 17.32 | Carme | 2002-01–2026-01 |
| `JMRD218` | 6 | 8776.9 | 20 | 0.245″ | 0.173″ | 11.779 | 0.1890 | 29.50 | 261.2 | 17.24 | Himalia | 2002-01–2026-01 |
| `JMRD214` | 9 | 8775.9 | 23 | 0.374″ | 0.265″ | 22.990 | 0.1847 | 165.04 | 712.2 | 16.74 | Carme | 2002-01–2026-01 |
| `JMRD242` | 4 | 8414.8 | 35 | 0.388″ | 0.274″ | 22.397 | 0.2806 | 164.56 | 684.8 | 16.98 | Carme | 2003-02–2026-02 |
| `JMRD238` | 5 | 8394.1 | 29 | 0.248″ | 0.175″ | 24.567 | 0.1907 | 166.80 | 786.6 | 17.44 | Carme | 2001-12–2024-12 |
| `JMRD203` | 5 | 8394.0 | 19 | 0.178″ | 0.126″ | 22.465 | 0.2140 | 164.96 | 687.9 | 17.46 | Carme | 2001-12–2024-12 |
| `JMRD257` | 4 | 8385.7 | 31 | 0.230″ | 0.162″ | 21.566 | 0.2548 | 150.97 | 647.0 | 17.34 | Ananke (Hermippe) | 2003-02–2026-01 |
| `JMRD223` | 4 | 8384.8 | 27 | 0.243″ | 0.172″ | 12.155 | 0.2195 | 31.22 | 273.8 | 17.34 | Himalia | 2003-02–2026-01 |
| `JMRD258` | 4 | 8384.7 | 23 | 0.213″ | 0.151″ | 23.887 | 0.2700 | 164.05 | 754.2 | 17.72 | Carme | 2003-02–2026-01 |
| `JMRD251` | 8 | 8363.3 | 27 | 0.266″ | 0.188″ | 21.156 | 0.2531 | 147.31 | 628.6 | 17.24 | Ananke | 2002-01–2024-12 |
| `JMRD234` | 5 | 8363.3 | 22 | 0.121″ | 0.086″ | 23.700 | 0.2091 | 164.22 | 745.4 | 17.36 | Carme | 2002-01–2024-12 |
| `JMRD253` | 4 | 8363.3 | 23 | 0.274″ | 0.194″ | 24.324 | 0.1967 | 165.08 | 775.0 | 18.09 | Carme | 2002-01–2024-12 |
| `JMRD210` | 7 | 8363.3 | 28 | 0.226″ | 0.160″ | 17.900 | 0.3450 | 49.45 | 489.3 | 17.00 | Carpo | 2002-01–2024-12 |
| `JMRD304` | 5 | 8363.3 | 18 | 0.153″ | 0.108″ | 23.443 | 0.3416 | 164.46 | 733.3 | 17.54 | Carme | 2002-01–2024-12 |
| `JMRD227` | 7 | 8362.4 | 35 | 0.360″ | 0.254″ | 23.071 | 0.2061 | 165.84 | 715.9 | 17.26 | Carme | 2002-01–2024-12 |
| `JMRD231` | 6 | 8361.2 | 20 | 0.291″ | 0.206″ | 23.067 | 0.5030 | 154.90 | 715.7 | 17.68 | Pasiphae | 2002-01–2024-12 |
| `JMRD226` | 5 | 7972.2 | 30 | 0.327″ | 0.231″ | 24.574 | 0.2744 | 166.96 | 787.0 | 17.05 | Carme | 2003-02–2024-12 |
| `JMRD241` | 5 | 7972.2 | 26 | 0.275″ | 0.195″ | 24.110 | 0.3171 | 163.67 | 764.8 | 18.14 | Carme | 2003-02–2024-12 |
| `JMRD243` | 5 | 7972.2 | 17 | 0.172″ | 0.122″ | 22.850 | 0.2467 | 146.83 | 705.6 | 17.93 | Pasiphae | 2003-02–2024-12 |
| `JMRD250` | 4 | 7972.2 | 24 | 0.229″ | 0.162″ | 23.041 | 0.2258 | 166.41 | 714.5 | 17.85 | Carme | 2003-02–2024-12 |
| `JMRD256` | 4 | 7972.1 | 21 | 0.153″ | 0.108″ | 20.861 | 0.3334 | 145.17 | 615.6 | 17.82 | Ananke (Euporie) | 2003-02–2024-12 |
| `JMRD263` | 4 | 7972.1 | 23 | 0.213″ | 0.151″ | 21.059 | 0.1964 | 147.79 | 624.3 | 18.34 | Ananke (Core) | 2003-02–2024-12 |
| `JMRD233` | 5 | 7971.2 | 21 | 0.173″ | 0.122″ | 22.569 | 0.2307 | 165.29 | 692.7 | 18.00 | Carme | 2003-02–2024-12 |
| `JMRD301` | 5 | 7953.2 | 20 | 0.164″ | 0.116″ | 20.110 | 0.1839 | 144.75 | 582.6 | 17.15 | Ananke (Euporie) | 2003-02–2024-12 |
| `JMRD306` | 5 | 7619.6 | 17 | 0.252″ | 0.178″ | 23.211 | 0.2296 | 164.04 | 722.4 | 18.06 | Carme | 2005-03–2026-01 |
| `JMRD261` | 4 | 7537.0 | 21 | 0.231″ | 0.163″ | 23.803 | 0.3089 | 164.18 | 750.2 | 17.22 | Carme | 2002-01–2022-08 |
| `JMRD303` | 5 | 7207.0 | 15 | 0.238″ | 0.168″ | 23.501 | 0.3014 | 163.38 | 736.0 | 17.75 | Carme | 2005-03–2024-12 |
| `JMRDS49` | 6 | 7179.2 | 21 | 0.323″ | 0.229″ | 22.757 | 0.3094 | 163.24 | 701.3 | 17.58 | Carme | 2002-01–2021-09 |
| `JMRD302` | 6 | 7129.8 | 18 | 0.209″ | 0.148″ | 23.377 | 0.4285 | 139.28 | 730.2 | 17.42 | Pasiphae | 2003-02–2022-09 |
| `JMRD252` | 4 | 6788.0 | 27 | 0.262″ | 0.185″ | 23.970 | 0.1613 | 164.50 | 758.1 | 17.16 | Carme | 2003-02–2021-09 |
| `JMRD201` | 4 | 6383.6 | 18 | 0.260″ | 0.184″ | 22.294 | 0.2157 | 165.00 | 680.0 | 17.77 | Carme | 2005-03–2022-09 |
| `JMRD236` | 5 | 5965.9 | 33 | 0.323″ | 0.228″ | 22.706 | 0.2232 | 162.50 | 699.0 | 17.06 | Carme | 2002-01–2018-05 |

### Single-opposition candidates (3)

These elements describe the **2003 observation epoch**. The viewer advances only mean anomaly to the 2025 reference date. The plotted positions are illustrative, not recovery predictions.

| Designation | Opp. | Arc (d) | Obs | 2D RMS | 1D RMS | `a` (Mkm) | `e` | `i` (°) | `P` (d) | `H_V` | Family | Date span |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `JMRD235` | 1 | 29.8 | 10 | 0.235″ | 0.166″ | 23.016 | 0.1961 | 163.86 | 713.3 | 17.57 | Carme | 2003-02–2003-03 |
| `JMRD237` | 1 | 7.1 | 8 | 0.193″ | 0.137″ | 22.829 | 0.2600† | 164.50 | 704.7 | 17.28 | Carme | 2003-02–2003-02 |
| `JMRD239` | 1 | 7.1 | 7 | 0.181″ | 0.128″ | 21.604 | 0.2600† | 163.38 | 648.7 | 16.73 | Carme | 2003-02–2003-02 |

† `JMRD237` and `JMRD239` span just seven days. The fits fix **only eccentricity** at 0.26 (the rounded median of the known Carme group in the bundled catalog). The table shows the more compact solution; wider orbits fit nearly as well. The other elements are conditional on this choice.
