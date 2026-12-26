# External Public Moon Candidate Sources

This document attributes the **nine additional multi-opposition Jovian irregular moon candidates** discovered or linked by other researchers and shared publicly, plus **three additional ITF + archival linkages** found in this project (`S229424`, `j4c0371`, `j1c0071`; pending collaborator review). They are included in:

- **Orbit explorer (marked with squares `■`):** [`viz/jupiter_jmrd_3d_orbits.html`](viz/jupiter_jmrd_3d_orbits.html) (both 3D Orbits and 2D Polar Atlas)
- **Astrometry copy:** [`data/astrometry/extra_unpublished_moons.txt`](data/astrometry/extra_unpublished_moons.txt) (`350` lines, `12` blocks, 80-column MPC format)
- **Catalog & 1,000-yr mean elements:** [`catalog/`](catalog/) ([`multi_opp_moons_catalog.csv`](catalog/multi_opp_moons_catalog.csv), [`multi_opp_moons_catalog.json`](catalog/multi_opp_moons_catalog.json), [`mean_elements_1000yr.csv`](catalog/mean_elements_1000yr.csv), [`mean_elements_1000yr.json`](catalog/mean_elements_1000yr.json), [`MEAN_ELEMENTS_1000YR.md`](catalog/MEAN_ELEMENTS_1000YR.md))

---

## Summary Table (12 Candidates)

Local names use the earliest ITF tracklet in each linkage by observation time, excluding archival precoveries. `as09c2b` and `S229424` were previously listed as `K1054c1` and `JMRDS12`, respectively.

| Local Name | Public Designation | Group | Opp | Obs | Arc (d) | Date Span | 2D RMS | `H_V` | Primary Public Source(s) |
|---|---|---|---:|---:|---:|---|---:|---:|---|
| `as09c2b` | `case K` / `MLJ01` | Himalia | 8 | 50 | 8337.9 | 2003-02–2025-12 | 0.348″ | 16.95 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) · [MoonSearch `MLJ01`](https://sso.fullnode.pro/n-sats/mlj01/) |
| `j3c139b` | `j1161c4` (4th case) | Himalia | 4 | 22 | 6056.5 | 2009-06–2026-01 | 0.250″ | 17.53 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `j17E09a` | `j17E09a` (`case J`) | Carme | 4 | 34 | 3225.9 | 2017-03–2026-01 | 0.402″ | 16.85 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `j17W29a` | `j17W29a` (`case W`) | Carme | 6 | 40 | 5995.1 | 2009-08–2026-01 | 0.319″ | 17.44 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `K705622` | `J-B6419F` | Carme | 8 | 35 | 5970.8 | 2009-09–2026-01 | 0.181″ | 17.66 | [Skydex](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `J-B6419F`](https://sso.fullnode.pro/n-sats/j-b6419f/) |
| `as07c2b` | `MLJ03` | Carme | 8 | 37 | 8364.8 | 2003-02–2026-01 | 0.242″ | 17.40 | [Skydex](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `MLJ03`](https://sso.fullnode.pro/n-sats/mlj03/) |
| `j17W59b` | `J-FE07F9` | Carme | 7 | 43 | 8381.7 | 2003-02–2026-01 | 0.272″ | 17.28 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `J-FE07F9`](https://sso.fullnode.pro/n-sats/j-fe07f9/) |
| `J0c6a` | `JW-174BF7` | Carme | 5 | 20 | 7977.7 | 2003-02–2024-12 | 0.291″ | 17.56 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `JW-174BF7`](https://sso.fullnode.pro/n-sats/jw-174bf7/) |
| `as03c1b` | `J-A4CE1C` | Carme | 6 | 22 | 7950.2 | 2003-02–2024-12 | 0.265″ | 17.36 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `J-A4CE1C`](https://sso.fullnode.pro/n-sats/j-a4ce1c/) |
| `S229424` | `JMRDS12` / `j1c142b` / `j3131c5` | Carme | 4 | 33 | 5613.8 | 2010-09–2026-01 | 0.535″ | 17.62 | This project (ITF + 2011 CFHT; pending review) |
| `j4c0371` | `j3c115a` / `j2055c2` | Ananke | 4 | 17 | 5646.7 | 2010-07–2025-12 | 0.434″ | 17.30 | This project (ITF + 2010 CFHT; pending review) |
| `j1c0071` | `K705616` / `j1c125a` | Carme | 4 | 12 | 2398.4 | 2018-05–2024-12 | 0.182″ | 18.00 | This project (ITF + 2018 DECam; pending review) |

---

## Attribution & Links by Publication

### 1. James Mifflin — *4 candidate moons of Jupiter* (Dec 21, 2026)
- **Post:** https://skydex.org/jupiter-itf-2011-2026
- **Candidates:**
  - **`as09c2b`** (`case K` / `MLJ01`, Himalia group) — ITF tracklets: `as09c2b`, `K705608`, `K1054c1`, `j1c126b`, `j2075c3`. Extended back to February 2003 with 33 archival CFHT/DECam positions by Anton Sibilev ([MoonSearch `MLJ01`](https://sso.fullnode.pro/n-sats/mlj01/), follow-up posted Dec 22, 2026). *(The single position-constrained 2009 WFI stack is excluded from the catalog fit.)*
  - **`j17W29a`** (`case W`, Carme group) — ITF tracklets: `j17W29a`, `jw35006`, `j6c7b2b`, `j3c134b` (2021 positions), `j3c023c`, `j1160c6`, plus 10 archival 2009-08-23 CTIO Blanco/Mosaic II (`807`) positions (`blanco.csv`).
  - **`j17E09a`** (`case J`, Carme group) — ITF tracklets: `j17E09a`, `C3za1Kr`, `j2c1241`, `K705604`, `j3133c6`.
  - **`j3c139b`** (`j1161c4`, 4th case, Himalia group) — ITF tracklets: `j1161c4`, `j3c139b`, `j4c054b`, `j3c025z`, `j2145c1`, plus 2009-06-22 and 2017-02-24 Subaru (`T09`) precoveries (4 oppositions, 2009–2026).

### 2. Anton Sibilev — *4 candidate irregular satellites of Jupiter and Saturn — ITF linkages and additional archival astrometry* (Dec 22, 2026)
- **Post:** https://skydex.org/jupiter-saturn-itf-2003-2026 · **MoonSearch index:** https://sso.fullnode.pro/n-sats/
- **Jovian candidates** *(noting overlapping earlier ITF linkages by James Mifflin and Aditya Singh)*:
  - **`K705622`** (`J-B6419F`, Carme group) — https://sso.fullnode.pro/n-sats/j-b6419f/ — ITF tracklets: `K705622`, `j1c143a`, `j2c046c`, `j1152c8`, plus 17 archival CFHT/DECam positions (2009–2018) and 2 local 2016-02-05 Subaru (`T09`) detections.
  - **`as07c2b`** (`MLJ03`, Carme group) — https://sso.fullnode.pro/n-sats/mlj03/ — ITF tracklets: `as07c2b`, `j4c3sep`, `j4c1241`, `j1069c4`, `j1152c3`, `j3134c1`, plus 10 archival CFHT/DECam positions (2003, 2010, 2018) and 2005–2006 Subaru (`T09`) precoveries.

### 3. Anton Sibilev — *3 candidate irregular satellites of Jupiter — ITF linkages and archival astrometry* (Dec 24, 2026)
- **Post:** https://skydex.org/jupiter-irregulars-itf-2003-2026 · **MoonSearch index:** https://sso.fullnode.pro/n-sats/
- **Jovian candidates:**
  - **`j17W59b`** (`J-FE07F9`, Carme group) — https://sso.fullnode.pro/n-sats/j-fe07f9/ — ITF tracklets: `j17W59b`, `j4c110b` (2021 positions), `j1167c4`, plus 2003, 2010, 2017, 2018, and 2022 archival CFHT/DECam positions.
  - **`J0c6a`** (`JW-174BF7`, Carme group) — https://sso.fullnode.pro/n-sats/jw-174bf7/ — ITF tracklets: `J0c6a`, `K1055c5`, `j1c024a`, plus 4 archival CFHT/DECam positions (2003, 2017).
  - **`as03c1b`** (`J-A4CE1C`, Carme group) — https://sso.fullnode.pro/n-sats/j-a4ce1c/ — ITF tracklets: `as03c1b`, `j3c017b`, `j4c4sep`, plus 9 archival CFHT/DECam positions (2003, 2010, 2018).

### 4. This project — 3 additional ITF + archival linkages (Dec 24–25, 2026, pending collaborator review)
- **`S229424`** (Carme group, 4 oppositions, 33 obs, 2010–2026) — ITF tracklets: `S229424` (`2010-09-08`, `675`/`568`), `JMRDS12` (`2010-10-02`, `T14`), `j1c142b` (`2024-12-02/03`, `T09`), `j3131c5` (`2026-01-19/20/21`, `269`), plus 7 archival `2011-08-05` CFHT MegaCam (`T14`) detections.
- **`j4c0371`** (Ananke group, 4 oppositions, 17 obs, 2010–2025) — 8 archival `2010-07-08` CFHT MegaCam (`T14`) detections, plus ITF tracklets: `j4c0371` (`2021-09-05/06`, `568`), `j3c115a` (`2024-12-02/03`, `T09`), `j2055c2` (`2025-12-23`, `269`).
- **`j1c0071`** (Carme group, 4 oppositions, 12 obs, 2018–2024) — 2 archival `2018-05-11/12` DECam (`W84`) per-night stack centroids (from 8 + 6 frames), plus ITF tracklets: `j1c0071` (`2021-09-05/06`, `568`), `K705616` (`2022-08-30`, `807` — confirmed distinct from `S/2017 J 12`, separated by `138.3″` on `2022-08-30`), `j1c125a` (`2024-12-02/03`, `T09`).

---

## Astrometry & Fit Notes
- [`data/astrometry/extra_unpublished_moons.txt`](data/astrometry/extra_unpublished_moons.txt) contains the combined astrometry for all 12 candidates under their local names (`350` lines, `339` non-blank 80-column MPC records across 12 blocks).
- For **`j17E09a`**, **`j17W29a`**, and **`j17W59b`**, the catalog orbits and 1,000-year mean elements also incorporate additional public MPC ITF observations overlapping those tracklets (bringing their fitted counts to `34`, `40`, and `43` observations, respectively).
- All 12 orbits were independently refit in `JupDynamics` (`DOP853`, common epoch `2025-01-01 00:00 TDB`, `JD 2460676.5`) and integrated for 1,000 years (`2025–3025`) to obtain mean elements.

## Additional Acknowledgments
- **Aditya Singh** — independent recovery of `JMRD258` ([https://skydex.org/jmrd258](https://skydex.org/jmrd258), Dec 17, 2026) and earlier ITF trials overlapping `K705622` / `as07c2b`.
- Observational data originate from the **Minor Planet Center Isolated Tracklet File (ITF)** and public archives of **CFHT/MegaCam** (`T14`), **CTIO Blanco/DECam & Mosaic II** (`W84`, `807`), and **Subaru/HSC & Suprime-Cam** (`T09`, `568`, `269`).
