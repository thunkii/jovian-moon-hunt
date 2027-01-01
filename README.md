# 37 Irregular Jupiter Moon Candidates


[3D orbits](https://thunkii.github.io/jovian-moon-hunt/viz/jupiter_jmrd_3d_orbits.html) · [Sam's writeup](https://groups.io/g/mpml/topic/122798337) · [Skydex](https://skydex.org/jmrd-jovian-moons-2001-2026)

Jovian families: [Size–frequency distribution](https://thunkii.github.io/jovian-moon-hunt/viz/jupiter_families.html) · [V-shapes](https://thunkii.github.io/jovian-moon-hunt/viz/jupiter_families.html#v)

Giant-planet polar atlases: [Index](https://thunkii.github.io/jovian-moon-hunt/viz/) · [Jupiter](https://thunkii.github.io/jovian-moon-hunt/viz/jupiter_jmrd_3d_orbits.html#atlas) · [Saturn](https://thunkii.github.io/jovian-moon-hunt/viz/saturn_moons_polar.html) · [Uranus](https://thunkii.github.io/jovian-moon-hunt/viz/uranus_moons_polar.html) · [Neptune](https://thunkii.github.io/jovian-moon-hunt/viz/neptune_moons_polar.html)


Throughout 2026, Sam Deen, with assistance from K Ly and other members of the Asteroid Hunters Discord, found several new irregular moons of Jupiter in archival imagery from 2002, 2003, and 2005, primarily pointings from the Subaru Telescope (`T09`) Suprime-Cam and the Canada-France-Hawaii Telescope (`T14`) MegaCam, the latter during its commissioning. These images were taken by Scott Sheppard and Brett J. Gladman as part of their successful irregular moon search, but they missed many of the fainter satellites that have been identified more recently or not at all.

The vast majority of the search was conducted by hand, with Sam looking over the Subaru and CFHT pointings to identify moving targets, eliminate artifacts, asteroids, and other junk, and where possible, extending short-arc moons through later telescope imagery and ITF tracklets. This enabled the identification of over 60 new `JMRD*` moon candidates. By the end of Phase 2, **24** had multi-year arcs that matched none of the existing 115 published Jovian moons, and **3** had one-opposition orbits from 2003. The combined astrometry from the first phase was submitted to the MPC by Sam on 15 December 2026, and is provided as-is in `data/mpc_submissions/JMRD2 moons [CFHT|DECam|Subaru]_ades.psv`.

In the final phase of the project, I (Maia K) used AI tools (Gemini 4 Neon, GPT-6.3 Astra, high thinking) to cross-check the Jovian moon discoveries via an automated archival search and N-body orbit fitter, contained in this repository. Doing so allowed the independent confirmation of 12 of the moon candidates, extended the orbital arcs of several moons, and allowed multi-year followup of `JMRD252` as well as an additional 2002 precovery of Jupiter LXIII. Whenever candidates were identified by AI, the astrometry and photometry was manually vetted and confirmed by Sam; some automated leads proved to be imaging artifacts.

After initial publication, [Aditya Singh](https://github.com/adonis-singh) was able to recover 11 of the single-opposition and unlinked moon candidates from later archival astrometry and the ITF using AI assistance (Gemini 4 Neon; see [repo](https://github.com/adonis-singh/jovian-candidate) and [Skydex entry](https://skydex.org/jmrd258) for `JMRD258`). We subsequently recovered 3 more candidates to multi-year arcs and eliminated some as precoveries of known moons or unbound to Jupiter. Sam has since reviewed and confirmed the linkages, bringing the total count of recovered moons from 19 to 27 (of which 8->24 are multi-opposition). The Phase 1–2 combined JMRD astrometry is found in `data/astrometry/jmrd_all_combined.mpc`; additional linkage astrometry is found in `data/astrometry/additional_moon_links.mpc`. Phase 2 (new archival astrometry, 2002 timing corrections, and unlinked 2005 Subaru candidates) was submitted to the MPC on 30 December 2026. All Phase-1 and Phase-2 ADES submission files are archived in `data/mpc_submissions/`.

On 31 December 2026, Eric Michael Magvas [independently recovered ten JMRD candidates](https://skydex.org/jupiter-twelve-moons-longer-paths) over 16–21 years, including `JMRDS49` and the pairs `JMRD206` = `JMRD251` and `JMRD216` = `JMRD304`. That brings the JMRD catalog to **34 multi-opposition and 3 single-opposition candidates**. The new positions are in [`jmrd_recoveries.mpc`](data/astrometry/jmrd_recoveries.mpc); the original submissions are unchanged. The joint fits include 48 ITF positions across nine of these JMRDs ([tracklet breakdown](SOURCES.md#8-eric-michael-magvas--two-skydex-reports-dec-31-2026)).

All of these candidates are tiny, with `H_v` greater than 16.5, and will likely not receive permanent names. 26 are in the Carme group, 3 in Pasiphae, 5 in Ananke (`JMRD251` unassigned to a subgroup, `JMRD263` core Ananke, `JMRD257` Hermippe, `JMRD256` and `JMRD301` in the Euporie subgroup), 2 in the Himalia group (`JMRD223`, `JMRD218`), and 1 in the Carpo group (`JMRD210`).

The [catalog](catalog/MEAN_ELEMENTS_1000YR.md#family-summary) groups six prograde objects together as **Carpo**: Carpo, `S/2018 J 4`, Valetudo, `JMRD210`, and Magvas’s two candidates `j4c0161` (`EMv29`) and `j1c101a` (`EMv44`). Themisto remains in **Other Prograde**.

All code and other files in this repo, excluding the supplied astrometry and family classifications, are AI-generated. They are provided for the purposes of replication, documentation, and completeness. Instructions for recreating the moon searches are given in `REPLICATION.md`.

## Other moon projects and catalogue of irregulars

**Adding a new report?** [Update the Jovian catalog from ADES](EXTERNAL_MOONS.md) for one or more external candidates, including joint refits, 1,000-year means and viewer updates.

Other researchers have published **62** additional Jovian moon candidates, including work by James Mifflin, Anton Sibilev, Matthew Lee, Paul Friend and Eric Michael Magvas. Magvas [reported 41 candidates](https://skydex.org/jupiter-forty-one-moon-candidates) and added astrometry for `jw8120c` and `JUL0005` (`J4c8`, formerly `j4c103b`), already in the catalog. **4** additional 3–6-opposition ITF + archival linkages (`S229424`, `j4c0371`, `j1c0071`, `jw14948`) have been added by this project, with details and links in [`SOURCES.md`](SOURCES.md). Some additional arc extensions and corrections for known Jupiter moons are provided by K Ly and Maia K (with three pending review).

The Jovian extra-moon astrometry is copied in [`data/astrometry/extra_unpublished_moons.mpc`](data/astrometry/extra_unpublished_moons.mpc); the Saturn and Uranus candidate astrometry is in [`data/astrometry/outer_extra_moons.mpc`](data/astrometry/outer_extra_moons.mpc) (plus eleven Saturn and one Uranus published-moon precovery extensions in [`data/astrometry/saturn_published_extensions.mpc`](data/astrometry/saturn_published_extensions.mpc) and [`data/astrometry/uranus_published_extensions.mpc`](data/astrometry/uranus_published_extensions.mpc)); their osculating elements and N-body means (1,000 years for Saturn, 100,000 years for Uranus) are in [`data/orbits/outer_extra_moons.json`](data/orbits/outer_extra_moons.json).

The orbits and mean elements for **215 multi-opposition Jovian moons and candidates**, their available astrometry, and the other giant planets’ irregular moon catalogs are in [`catalog/`](catalog/). (Jupiter: [`multi_opp_moons_*`](catalog/multi_opp_moons_catalog.csv), [`mean_elements_1000yr.*`](catalog/mean_elements_1000yr.csv); Saturn/Uranus/Neptune: [`outer_irregular_moons.*`](catalog/outer_irregular_moons.csv), [`OUTER_IRREGULAR_MOONS.md`](catalog/OUTER_IRREGULAR_MOONS.md); three-planet moon ↔ tracklet crosswalk: [`TRACKLET_CROSSWALK.md`](catalog/TRACKLET_CROSSWALK.md), [`tracklet_crosswalk.csv`](catalog/tracklet_crosswalk.csv)). Parallel ADES 2022 PSV (`.psv`) equivalents are provided alongside the 9 MPC80 astrometry files in `data/astrometry/` and [`catalog/multi_opp_moons_astrometry.psv`](catalog/multi_opp_moons_astrometry.psv) (rebuilt via [`pipelines/build_ades_psv.py`](pipelines/build_ades_psv.py)). The data is also included in the 2D polar orbit visualizations in [`viz/`](viz/) (see the [four-planet launcher](https://thunkii.github.io/jovian-moon-hunt/viz/)), where each planet uses a distinct irregular-family color palette.


## JMRD orbit catalogue

### Multi-opposition moons (34)
The orbital elements are given in the table below as of **`2025-01-01 00:00 TDB`** (and in `data/orbits/jmrd_orbits.csv`).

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
The orbital elements are given for the **2003 observation epoch**, and with an assumed Carme-like eccentricity of 0.26 for the short-arc moons `JMRD237` and `JMRD239`. There is not enough data to fit an unconstrained orbit, and other solutions are possible.

| Designation | Opp. | Arc (d) | Obs | 2D RMS | 1D RMS | `a` (Mkm) | `e` | `i` (°) | `P` (d) | `H_V` | Family | Date span |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `JMRD235` | 1 | 29.8 | 10 | 0.235″ | 0.166″ | 23.016 | 0.1961 | 163.86 | 713.3 | 17.57 | Carme | 2003-02–2003-03 |
| `JMRD237` | 1 | 7.1 | 8 | 0.193″ | 0.137″ | 22.829 | 0.26 (fixed) | 164.50 | 704.7 | 17.28 | Carme | 2003-02–2003-02 |
| `JMRD239` | 1 | 7.1 | 7 | 0.181″ | 0.128″ | 21.604 | 0.26 (fixed) | 163.38 | 648.7 | 16.73 | Carme | 2003-02–2003-02 |

---
<img src="https://raw.githubusercontent.com/thunkii/jovian-moon-hunt/refs/heads/main/classification_table.png" width="300">