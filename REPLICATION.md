# Replication Guide

This document explains how to reproduce the orbit fits, interactive 3D orbital visualization, and archival Subaru/CFHT image searches from scratch.

---

## Environment Setup

Python **3.10+** is required. All scientific dependencies are pure PyPI packages (`numpy`, `scipy`, `numba`, `astropy`, `sep`, `certifi`).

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

## Replicating survey components

### N-body orbit fitting

The multi-opposition fitter searches distance and radial velocity on promising pairs, then refits **every** position at equal weight. It uses the Jupiter system barycenter, planetary tides, Jupiter J2, and an averaged Galilean quadrupole during coarse range search (`step > 0.5 d`), switching to explicit analytical circular equatorial Galilean satellites in final refinement (`step <= 0.5 d`) and `DOP853` propagation. Final elements are ecliptic J2000, epoch 2025-01-01 TDB. `rms_2d_arcsec` is the RMS sky separation, `max_res_arcsec` the worst observation. A multi-opposition fit must be bound, with RMS ≤1″ and peak ≤3″. Oppositions are separated by a gap of more than 120 days. Failure does not rule out all possible orbits.

The repository bundles `data/ephemeris/vec0126_ssb.npz` (JPL Horizons 2001–2026 SSB state vectors), `data/orbits/mpc_obscodes.json`, `data/orbits/known_moons_elements.json`, and `data/orbits/viewer_atlas.json`, so you can verify the N-body orbit fitter and rebuild the 3D visualization completely offline.

#### Fit a single moon
```bash
# Four-opposition Himalia candidate (JMRD223, 2003–2026)
python pipelines/05_fit_orbits.py --target JMRD223

# 18.6-year multi-year Carme moon (JMRD252, 27 obs, 2003–2021)
python pipelines/05_fit_orbits.py --target JMRD252
```

#### Rebuild the 25-candidate orbit tables

```bash
python pipelines/05_fit_orbits.py
```

This replaces `data/orbits/jmrd_orbits.json` and `data/orbits/jmrd_orbits.csv`. The default catalog merges three MPC80 inputs under `data/astrometry/`:

- `jmrd_all_combined.mpc` — numerically ordered combined catalog incorporating the 12 linkages below (including the `JMRD252` extension) and the `JMRD301`/`JMRD306` multi-opposition extensions (71 designations, 804 distinct lines, including the 3 `2010-09-12` `J1wc1` `304` ITF lines under `JMRD227`), also used for the Subaru cross-match. Includes the four `j2c041a` positions (2024 Dec 2–3, T09) under `JMRD226`.
- `additional_moon_links.mpc` — standalone copy of the 12 linkages, including the 27-observation `JMRD252` extension, the revised five-opposition JMRD241 (including four T14 positions from `jmrd_t09_linked_confirmed.mpc`, 2003 Feb 6), and three-opposition JMRD263 (kept for provenance; deduplicated on load). No files under `work/` are required.
- `jmrd_recoveries.mpc` — 161 additional records for ten recoveries: 102 positions from [Eric Michael Magvas](SOURCES.md#8-eric-michael-magvas--two-skydex-reports-dec-31-2026), three `JMRDS49` positions from `jmrd_new_T14_ades.psv`, 48 distinct ITF positions and eight observations copied from `JMRD206` and `JMRD216` under `JMRD251` and `JMRD304`. Both earlier names redirect to the merged orbits. The five disputed Feb 12, 2003 measurements of `JMRD231` and `JMRD243` are absent from these inputs.

The batch uses the long-arc and single-opposition rows of `data/orbits/jmrd_dispositions.csv`: **34 long-arc + 3 single-opposition, 818 unique measurements**. `JMRD205`'s observations already occur under `JMRD227` (`--target JMRD205` resolves to `JMRD227`), and `JMRD211` is aliased to `JMRD261` (`--target JMRD211` resolves to `JMRD261`). For `known` rows, `alias_of` records the published ID: `JMRD213` → S/2011 J 4, `JMRD221` and `JMRD224` → S/2021 J 7, `JMRD265` → S/2021 J 8. Only `alias` rows redirect `--target`. Known, unbound (`JMRD219`, `JMRD220`, `JMRD225`) and unresolved designations do not receive separate catalog entries.

Single-opposition fits retain 2003 elements (`epoch_fit`). Only `M_deg` is advanced by the Keplerian mean motion to `epoch_common` for illustration; the JSON `fit_elements` preserves the original anomaly. For JMRD237 and JMRD239 we fix `e = 0.26`, the median eccentricity of the 42 bundled known Carme members rounded to two decimals. We fit the other five parameters at the arc midpoint, without fixing semimajor axis or inclination. From converged solutions within 0.02″ RMS of the best we display the more compact orbit. Wider solutions (~32 Mkm) are comparably consistent with these seven-day arcs. Both exports flag `fixed_e`; these are **not** predictions for recovery.

#### Check proposed linkages separately

```bash
python pipelines/05_fit_orbits.py --input data/astrometry/additional_moon_links.mpc
```

Explicit inputs replace the default list and bypass the disposition and eccentricity settings. Repeat `--input` to combine files. Duplicate measurements count once and conflicting positions generate an error. Custom inputs default to a 14-day minimum. `--min-arc` filters a batch; `--target` bypasses the minimum and prints results unless output paths are provided. Custom batches write to `work/fit_orbits.json` and `work/fit_orbits.csv` unless you specify `--out-json` or `--out-csv`.

#### Make synthetic positions for Find_Orb (optional, offline)

```bash
python tools/make_synth.py data/astrometry/additional_moon_links.mpc --target JMRD252 -o work/example-synth
# To share a single file, build it and copy work/make_synth.pyz to another machine:
python tools/build_synth.py
```

The portable program includes the solver, Horizons vectors and station table, not any observations. On the receiving machine, use Python 3.10+ with the numerical dependencies installed:

```bash
python -m pip install "numpy>=1.26" "numba>=0.61" "scipy>=1.11" "astropy>=6"
python make_synth.pyz observations.mpc -o trial
```

Supply measured 80-column optical `C` records (or `-` for stdin), preserving leading spaces. Each designation is fitted independently, using all its observations and at least two oppositions separated by more than 120 days. Use `--target NAME` to select one designation or `--link-as Trial1` to **combine all rows** under one name. The bundled stations are 269, 304, 500, 568, 807, T09, T14, T15 and W84; `--obscodes` accepts a replacement table like `data/orbits/mpc_obscodes.json`.

By default the script predicts UTC midnight seven days before the first day and seven days after the end of each apparition, plus 2024-12-29, 2025-01-01 and 2025-01-04. Change the padding with `--pad-days N`, or **replace** the schedule with one or more `--date YYYY-MM-DD` options. Keep observations and predictions inside the ephemeris window (2001-11-02 to 2026-02-26 UTC, allowing for integration margins). The output directory must be new. Each designation gets:

- `*_observed.mpc`: supplied rows in time order (only `--link-as` replaces their designations).
- `*_synthetic.mpc`: light-time-corrected geocentric predictions, blank magnitudes, `Synth` in columns 73–77 and station `500`.
- `*_mixed.mpc`: both sets, for initialization only. **`Synth` does not set zero weight. Never submit model rows or use them as evidence for a linkage.**
- `fit.json` and `Find_Orb.txt`: measured-only fit statistics, state, prediction dates and suggested `fo` commands to run from that folder. Use the observed-only file for assessment. These are trial orbits, not identifications.

### Update the Jovian catalog from an external report

Use [`pipelines/update_external_moons.py`](pipelines/update_external_moons.py) for a new ADES table or additional measurements of existing external candidates. [Instructions and examples](EXTERNAL_MOONS.md) cover identities, offline fitting, preview, installation and verification. Stage 6 by itself only renders existing orbits.

### Rebuild & open the 3D explorer and polar atlas (< 1 second)
```bash
python pipelines/06_build_3d_viewer.py
open viz/jupiter_jmrd_3d_orbits.html   # macOS (or open in any modern browser)
```
The output HTML embeds the data and `viz/orbital_atlas.js`. The 3D panel uses Canvas; the atlas uses SVG. Styling loads from the Tailwind Play CDN. Publish the HTML directly via **GitHub Pages**; append `#atlas` to open the 2D panel. Select a moon in either view, switch tabs to compare, or use **Fit family** to zoom in. Both panels use family colors, with Other Prograde in orange, Carpo in green, and the Galilean and inner moons in gray. Known moons are circles; long-arc and single-opposition JMRDs are filled and hollow diamonds, respectively.

- **Epoch view and 3D:** the roster comes from `jmrd_orbits.json` (37), `known_moons_elements.json` (115), and the 66 other candidates in `viewer_atlas.json`. The viewer-only supplement `data/orbits/viewer_atlas.json` supplies complete 2025-01-01 TDB ecliptic elements and fit statistics for 28 known moons with extended arcs (308 additional observations, including S/2010 J 5, S/2010 J 6, and 3 unreviewed archival extensions of S/2017 J 7, S/2021 J 3, and S/2021 J 5 pending manual review) and two cleaned refits (Hegemone and S/2017 J 6). These are local N-body fits, not official updates to Horizons or MPC identifications. Stage 6 uses the other 85 Horizons solutions unchanged. The animation advances mean anomaly at a fixed Keplerian rate; the three single-opposition JMRD shapes are from 2003.
- **Observation coverage:** for the other 85 known moons, `known_metadata` supplies absolute magnitudes and, for the 77 irregular moons, local observation counts, oppositions, arc lengths and dates. These describe the local catalog, not the observations used by Horizons. The inspector shows the orbit epoch, not a local fit epoch, and reports no local RMS. The eight regular moons have JPL SSD magnitudes but no local astrometry.
- **Mean views:** the supplement also contains 2025–3025 numerical means for 34 long-arc JMRDs, all 115 known moons, and 66 other candidates (62 external + 4 project ITF/archival linkages; 215 total). Inclination is relative to the J2000 ecliptic or Jupiter’s orbital plane. No means are assigned to the three short JMRD arcs. The plotted radius is `a`, the angle is `i`, and the spans are `a(1 ± e)` using the selected elements, not integration extrema. The overview counts retrograde and prograde moons for the active layers and element set. The q–a–Q key below the plot is also included in SVG exports.
- **Carpo:** Search for `Carpo` with all sources selected to see all six members. The family layer counts only the three known moons; `JMRD210` is in **JMRD long-arc**, and `j4c0161` and `j1c101a` are in **Other public**.
- **Ananke subgroups:** in the December 2026 snapshot (42 Ananke-group moons; [live counts](catalog/MEAN_ELEMENTS_1000YR.md#family-summary)), three catalog subgroups — **Euporie** (7 moons, `⟨i_jorb⟩ = 144.15°–145.67°`), **Core Ananke** (23 moons, `⟨i_jorb⟩ = 147.3°–148.7°`) and **Hermippe** (8 moons, `⟨i_jorb⟩ = 150.0°–150.9°`) — are carried via the `subgroup` field in `catalog/` and `viewer_atlas.json`, shown in the inspector, tooltips, and moon list (and searchable there), and zoomable directly via the atlas **Fit family** menu.
- **Diameters:** only the atlas scales irregular-moon marker area with diameter, with a cap that relaxes as you zoom in. Markers are translucent, except for hollow single-opposition diamonds. The 3D view uses fixed sizes by marker type. Diamonds use the same outer area as circles of equal diameter, regardless of fill. Inner and Galilean moons use a separate compressed scale. Tooltips show twice the catalogued radius when available; `≈` marks estimates from `D = (1329 / √0.04) × 10^(−H_V / 5)` km. For objects without integrated means (the three short JMRD arcs), stage 6 uses the fitted `H_V`.

The supplement is a snapshot of derived quantities, not an astrometry archive. Rebuilding the HTML does not refit known moons or rerun the integrations. If replacing the input solutions, supply a corresponding supplement with `--atlas`; fetching Horizons alone does not refresh those fits or means.


### Jovian family size distributions and V-shapes

Open `viz/jupiter_families.html` and select `catalog/mean_elements_1000yr.json` when prompted, or serve the repository root with `python -m http.server --bind 127.0.0.1` and visit [the plots](http://127.0.0.1:8000/viz/jupiter_families.html). Over HTTP the page reads the catalog on load, including on GitHub Pages. **No separate plot build:** update the mean-elements JSON and reload. The page never fetches external observations.

The panels follow K Ly’s plots. They use the five named irregular families with integrated means; the Ananke subsets overlap their parent. Core Ananke, Hermippe and Euporie use `subgroup` directly. Euporie originally comprised seven Ananke members selected at mean `i_jorb < 146°`; the plots do not reclassify moons by inclination. Carme has two independent fit windows. The plot uses descending diameter ranks (ties keep consecutive ranks), then unweighted log–log regression inside the inclusive diameter limits. The displayed `q_c` is minus the slope; the formal standard error does not account for correlated counts, size errors or selection biases. The V panels use inverse diameter against `a_mean_mkm / 149.5978707`, `e_mean` and `i_jorb_mean_deg`, not a measurement of thermal drift. Exported rows are per visible panel, **not** a unique moon list.

### Ice-giant candidate orbits

The Uranus candidates have eccentricity and inclination cycles lasting thousands of years. A 1,000-year average can catch only part of a cycle: for `u24108b` and `u24112b`, the first millennium gives mean eccentricities of 0.142 and 0.298, versus 0.209 and 0.223 over 100,000 years. These are numerical means, not formal proper elements or a test of the proposed linkages. Published moons retain the JPL SSD means; Saturn candidates retain their 1,000-year means.

To regenerate the ice-giant candidate means offline from the checked-in inputs (REBOUND is optional for all other steps):

```bash
uv pip install 'rebound==4.4.11'
python pipelines/integrate_ice_giants.py --output outer_recomputed.json
```

Start at JD 2460676.5 TDB (2025-01-01) using `epoch_2025` in [`outer_extra_moons.json`](data/orbits/outer_extra_moons.json), **not** the fit-epoch elements or the previous averages. These are osculating elements relative to the host-system barycenter, in the J2000 ecliptic. The [initial massive-body states](data/ephemeris/outer_system_2025.json) are equatorial ICRF. REBOUND IAS15 (ε = 10⁻⁹) integrates a combined Sun + inner planets and the four giant-planet systems as point masses with massless satellites. The 300,000 equally spaced samples per candidate start at the epoch, three per Julian year; this output cadence is not the adaptive solver step. Average the instantaneous elements and Keplerian period; `i_porb` uses the moving host orbital plane. Extrema are sampled, not continuous bounds.

The script skips empty candidate lists. For a future Neptune candidate, add an entry to `neptune` using the Uranus record layout, including a Neptune-relative `epoch_2025`, family, provenance and observational metadata. The same 100,000-year integration runs independently for that host. Review the recomputed JSON before replacing `data/orbits/outer_extra_moons.json`. The `integration` object records the span and cadence by host; exported CSV rows distinguish `nbody_100000yr_mean`, `nbody_1000yr_mean` and `jpl_ssd_mean`.

To refresh the three standalone atlases and outer irregular catalog, run `python pipelines/build_saturn_uranus_polar.py` with the local JPL and Sheppard HTML snapshots in `work/saturn_uranus_atlas/sources/` and `work/other_tracklets/SatObs.txt.gz`. Those cached source files are not needed for the integration step.

### Obtain ephemerides of known moons

```bash
python pipelines/01_fetch_ephemerides.py --force
```
This queries:
1. **JPL Horizons (`VECTORS`, `500@0`, ICRF)** for Sun (`10`), Earth (`399`, 2-day step), Jupiter center and system barycenter (`599`, `5`), Mercury, Venus and Mars barycenters (`1`, `2`, `4`; all five-day steps), Saturn (`699`, 10-day step), Uranus (`799`, 20-day step), and Neptune (`899`, 20-day step) from `2001-11-01` to `2026-03-01`.
2. **Minor Planet Center (`ObsCodes.html`)** for topocentric geocentric parallax constants (`269`, `304`, `568`, `807`, `T09`, `T14`, `T15`, `W84`).
3. **JPL Horizons (`ELEMENTS`, `500@599`, Ecliptic)** at epoch `2025-01-01` for all **115 bound known moons of Jupiter** (`501–505`, `514–516`, and irregulars through `S/2021 J 8`). Rate-limited HTTP 503 responses are automatically retried sequentially.


### Query CADC CFHT MegaPrime survey fields (for use in CFHT tracklet search)

```bash
python pipelines/02_cfht_tracklet_search.py --query-cadc --out work/cfht_2003_frames.tsv
```

### Recreate the independent blind Subaru search and compare against the JMRD catalog

This pipeline conducts the automated search of 2002-2003 Subaru (`T09`) and 2003 CFHT (`T14`) pointings, recreating `subaru_blind_all.mpc`, and optionally compares them against an existing list of candidates in an external catalog, such as the JMRD moons in `jmrd_all_combined.mpc`.

There are **two different outputs**. The blind search outputs an automatically-generated list of moon candidates. The optional replay assigns the historical designations to tracks the search actually found and remeasures the extra visits. Neither stage reads `subaru_blind_all.mpc` or any JMRD astrometry. Only the comparison at the end needs the external catalog.

Start in the repository root with a fresh work directory.

```bash
pipeline=pipelines/03_subaru_blind_search.py
work=work/subaru_blind

# 1. Query CADC TAP (161 calibrated Suprime-Cam mosaics).
python "$pipeline" --work-dir "$work" --query-cadc

# 2. Fetch Maunakea (568) Horizons positions of 107 irregulars for both seasons.
python "$pipeline" --work-dir "$work" --fetch-known-ephem

# 3. Optional single-mosaic smoke test, then the full download and SEP extraction.
python "$pipeline" --work-dir "$work" --extract-obs SUPA0018418
python "$pipeline" --work-dir "$work" --extract-all

# 4. Blind T09 detection, Horizons classification and live IMCCE SkyBoT veto.
python "$pipeline" --work-dir "$work" --search --vet-skybot

# 5. Optional: apply historical review and remeasure selected T09 and T14 follow-up.
python "$pipeline" --work-dir "$work" --replay-review
cmp "$work/reviewed_candidates_mpc80.txt" data/astrometry/subaru_blind_all.mpc

# 6. Compare the remeasured catalog with the independent JMRD list.
python "$pipeline" --work-dir "$work" \
  --blind-file "$work/reviewed_candidates_mpc80.txt" \
  --crossmatch data/astrometry/jmrd_all_combined.mpc
```

#### What the steps do

- **Inventory and extraction.** The original ObsCore sky/time windows give 82 January 2002, 32 February 2003 and 47 March 2003 exposures. A target-name search misses fields such as `1A`. Allow for several GB of transfers. Raw `SUPA*p.fits.fz` files are deleted after successful extraction unless `--keep-fits` is set. Rerun `--extract-all` to resume. The search uses exactly the inventory when present; missing frames are an error. Original `step2` NPZ catalogs with matching JSON sidecars are also supported in `catalogs/`.
- **Measurements.** Strip legacy `PC00*` and `CDELT1/2`, use TPV distortion, and use the midpoint of `MJD-STR`/`MJD-END`. Windowed centroids, shape cuts and a per-CCD aperture correction reproduce the original SEP reduction. `PHOTZP` applies to integrated counts, not counts per second. The exposure median fixes `SUPA0018431` CCD 6 and `SUPA0018439` CCDs 3 and 6, needed for `S03B007`.
- **Blind output.** `--search` removes stationary detections across overlapping exposures and searches all visit combinations for triplets (L1), adjacent-night links (L2/L3) and high-SNR pairs (L4/L5). It tests projected escape speed and matches known moons by position and rate. `--vet-skybot` queries one cone per shared exposure, rejecting hits within 20″ of each candidate. Rerun after service failures; completed cones are cached in `skybot/` (remove that directory to refresh). Omitting this flag skips the asteroid veto. `blind_candidates.json` retains the known and vetoed tracks separately. `blind_candidates_mpc80.txt` contains the remaining **unreviewed** T09 leads with temporary `B` IDs. Compare those directly by omitting `--blind-file` in 6. Missing inputs never select the archived catalog implicitly.
- **Historical replay.** `--replay-review` uses the recorded detector selections in `data/survey/subaru_review.csv`, including the three known recoveries. It is not an automatic substitute for inspecting new candidates. A missing or ambiguous named track stops the replay. The extra Subaru visits are predicted from unrounded seeds: two catalog checks and two new SEP centroids on CADC SODA stamps. For `S03B001/002/003/007`, six reviewed CFHT triplets from Feb 24–25 are recalibrated against Gaia DR3, masked and shift-stacked along bound-orbit predictions. Fifteen T14 measurements have independent centroids; three use the stack position and individual aperture photometry. The joint fit must pass before export. `reviewed_candidates.json` records the source track, review notes and measurements. `reviewed_candidates_mpc80.txt` contains **79 records (61 T09 + 18 T14)** at the original precision. Replays reuse `stamps/` and `soda_tmp/`. Live service content, software versions and calibration changes can affect results; use `cmp` to check rather than assuming equality.

Run the offline regression suite with `python -m unittest discover -s tests -v`. After 5, set `JOVIAN_TEST_SURVEY=work/subaru_blind` for the same command to include a network-disabled full search and byte comparison using your cached images and catalogs.

### Offline comparison between the automated and JMRD candidate lists

```bash
python pipelines/03_subaru_blind_search.py \
  --blind-file data/astrometry/subaru_blind_all.mpc \
  --crossmatch data/astrometry/jmrd_all_combined.mpc
```

Expect **12 of 18** matches against 71 JMRD objects (closest same-visit separations `0.01″–0.23″`). Of the six unmatched tracks, `S02B001`, `S03B003` and `S03B009` have associations with known Jovian moons. Human review identified `S03B006` and `S03B013` as imaging artifacts and `S03B015` as a likely asteroid. All remain in the blind catalog so the automated results can be audited. These 18 blind tracks are a **separate sample** from the 37 JMRD orbits in the viewer.

For comparison, a run on the 161 survey catalogs with refreshed Horizons and SkyBoT data produced **223 unreviewed leads**, before selecting the 18 named tracks. Horizons classified 36 tracks of 31 distinct moons, and SkyBoT vetoed 6 more tracks. The unreviewed list matched 13 JMRD objects, including a pair on `SUPA0008207` and `SUPA0008215` near `JMRD218` that did not pass the original two-stamp check. These counts can change as external ephemerides are updated. The comparison checks all shared visits (within 2 seconds, 5″ maximum residual); only when there are none does it try short linear predictions (within 1.5 days, 10″). A positional match is not an orbit confirmation.


### Recover targets in CFHT SODA cutouts & vet with SkyBoT

To predict an object's sky position/rate from short-arc astrometry, fetch a calibrated CFHT MegaPrime cutout via **CADC SODA**, and check **IMCCE SkyBoT** for known asteroids:
```bash
python pipelines/04_jmrd_t09_cfht_recovery.py \
  --input data/astrometry/additional_moon_links.mpc \
  --target JMRD252 \
  --mjd 52695.3602 \
  --stn T14 \
  --soda-pid 691633p \
  --soda-radius 180 \
  --check-skybot
```
Note on CFHT MegaPrime astrometry: Raw 2003 MegaCam headers carry a systematic `~(-6", -1")` astrometric offset relative to ICRS/Gaia DR3. Always lock each cutout against Gaia DR3 stars (`jovian_moons.imaging.lock_gaia_offset`) before shift-and-stacking or exporting MPC 80-column positions.

---

## Full Survey Provenance (`legacy_scripts/`)

While `jovian_moons/` and `pipelines/` provide clean, portable, path-independent entry points, the exact multi-stage survey scripts used during the live hunt (including the full 161-frame Subaru `L1–L5` high-recall blind search, multi-epoch curved shift-and-stack recovery, and PNG blink-stamp generator) are preserved verbatim in `legacy_scripts/`:
- `legacy_scripts/cfht_survey/`: Original 2003 CFHT MegaPrime triplet extraction, Hill-sphere linking, and SODA stack recovery scripts.
- `legacy_scripts/jmrd_recovery/`: Subaru-to-CFHT audit and `JMRD252` Feb 25 / Mar 25–27 recovery scripts.
- `legacy_scripts/subaru_blind/`: End-to-end Run 1 (`step1`–`step6`) and Run 2 high-recall (`run2_high_recall.py`, `run2_cfht_soda_recover.py`, `run2_vet_stamps_and_skybot.py`) blind Subaru search scripts.

*(Note: scripts under `legacy_scripts/` reference original local scratch paths and are kept unmodified for historical provenance; use `pipelines/` and `jovian_moons/` for portable execution.)*

---

## Verification checklists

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
