# External Public Moon Candidate Sources

This document attributes the **21 additional multi-opposition Jovian irregular moon candidates** discovered or linked by other researchers and shared publicly, plus **four additional ITF + archival linkages** found in this project (`S229424`, `j4c0371`, `j1c0071`, `jw14948`; pending collaborator review). They are included in:

- **Orbit explorer (marked with squares `■`):** [`viz/jupiter_jmrd_3d_orbits.html`](viz/jupiter_jmrd_3d_orbits.html) (both 3D Orbits and 2D Polar Atlas)
- **Astrometry copy:** [`data/astrometry/extra_unpublished_moons.mpc`](data/astrometry/extra_unpublished_moons.mpc) (`682` lines, `658` records, `25` blocks, 80-column MPC format)
- **Catalog & 1,000-yr mean elements:** [`catalog/`](catalog/) ([`multi_opp_moons_catalog.csv`](catalog/multi_opp_moons_catalog.csv), [`multi_opp_moons_catalog.json`](catalog/multi_opp_moons_catalog.json), [`mean_elements_1000yr.csv`](catalog/mean_elements_1000yr.csv), [`mean_elements_1000yr.json`](catalog/mean_elements_1000yr.json), [`MEAN_ELEMENTS_1000YR.md`](catalog/MEAN_ELEMENTS_1000YR.md))

---

## Summary Table (25 Candidates)

Local names use the earliest ITF tracklet in each linkage by observation time, excluding archival precoveries. `as09c2b` and `S229424` were previously listed as `K1054c1` and `JMRDS12`, respectively.

| Local Name | Public Designation | Group | Opp | Obs | Arc (d) | Date Span | 2D RMS | `H_V` | Primary Public Source(s) |
|---|---|---|---:|---:|---:|---|---:|---:|---|
| `as09c2b` | `case K` / `MLJ01` | Himalia | 8 | 50 | 8337.9 | 2003-02–2025-12 | 0.348″ | 16.95 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) · [MoonSearch `MLJ01`](https://sso.fullnode.pro/n-sats/mlj01/) |
| `j3c139b` | `j1161c4` (4th case) | Himalia | 4 | 22 | 6056.5 | 2009-06–2026-01 | 0.250″ | 17.53 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `j17E09a` | `j17E09a` (`case J`) | Carme | 4 | 34 | 3225.9 | 2017-03–2026-01 | 0.402″ | 16.85 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `j17W29a` | `j17W29a` (`case W`) | Carme | 6 | 40 | 5995.1 | 2009-08–2026-01 | 0.319″ | 17.44 | [Skydex](https://skydex.org/jupiter-itf-2011-2026) |
| `K705622` | `J-B6419F` | Carme | 8 | 35 | 5970.8 | 2009-09–2026-01 | 0.181″ | 17.66 | [Skydex](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `J-B6419F`](https://sso.fullnode.pro/n-sats/j-b6419f/) |
| `as07c2b` | `MLJ03` | Carme | 9 | 39 | 8364.8 | 2003-02–2026-01 | 0.241″ | 17.39 | [Skydex](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `MLJ03`](https://sso.fullnode.pro/n-sats/mlj03/) |
| `j17W59b` | `J-FE07F9` | Carme | 7 | 43 | 8381.7 | 2003-02–2026-01 | 0.272″ | 17.28 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `J-FE07F9`](https://sso.fullnode.pro/n-sats/j-fe07f9/) |
| `J0c6a` | `JW-174BF7` | Carme | 6 | 27 | 8390.9 | 2002-01–2024-12 | 0.276″ | 17.41 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `JW-174BF7`](https://sso.fullnode.pro/n-sats/jw-174bf7/) |
| `as03c1b` | `J-A4CE1C` | Carme | 6 | 22 | 7950.2 | 2003-02–2024-12 | 0.265″ | 17.36 | [Skydex](https://skydex.org/jupiter-irregulars-itf-2003-2026) · [MoonSearch `J-A4CE1C`](https://sso.fullnode.pro/n-sats/j-a4ce1c/) |
| `j005c3` | `JD-E853F0683D` | Carme | 3 | 19 | 3609.3 | 2011-10–2021-09 | 0.160″ | 17.00 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `JD-E853F0683D`](https://sso.fullnode.pro/n-sats/jd-e853f0683d/) |
| `j4c1201` | `JW-2D4E47` | Ananke (Hermippe) | 4 | 15 | 3223.9 | 2016-02–2024-12 | 0.178″ | 17.70 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `JW-2D4E47`](https://sso.fullnode.pro/n-sats/jw-2d4e47/) |
| `j17E21a` | `JW-56EA46` | Carme | 6 | 45 | 7952.1 | 2003-02–2024-12 | 0.344″ | 17.13 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `JW-56EA46`](https://sso.fullnode.pro/n-sats/jw-56ea46/) |
| `j4c3seb` | `J-C1C88A` | Carme | 4 | 18 | 8381.8 | 2003-02–2026-01 | 0.242″ | 17.64 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `J-C1C88A`](https://sso.fullnode.pro/n-sats/j-c1c88a/) |
| `j1c0091` | `JD-30932A4A89-B` | Carme | 6 | 37 | 7207.0 | 2005-03–2024-12 | 0.241″ | 17.08 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `JD-30932A4A89-B`](https://sso.fullnode.pro/n-sats/jd-30932a4a89-b/) |
| `as02c2b` | `J-F303DF` | Carme | 7 | 22 | 8364.8 | 2003-02–2026-01 | 0.308″ | 17.42 | [Skydex](https://skydex.org/moonsearch-iii-jupiter-2003-2026) · [MoonSearch `J-F303DF`](https://sso.fullnode.pro/n-sats/j-f303df/) |
| `j17E18b` | `MLJ05` | Pasiphae | 6 | 19 | 7971.1 | 2003-02–2024-12 | 0.358″ | 17.34 | [MoonSearch `MLJ05`](https://sso.fullnode.pro/n-sats/mlj05/) (indep. 2019 recovery this project) |
| `j4c0041` | `JQ-6FCE8A2D18` | Carme | 6 | 19 | 8364.7 | 2003-02–2026-01 | 0.180″ | 17.60 | [MoonSearch `JQ-6FCE8A2D18`](https://sso.fullnode.pro/n-sats/jq-6fce8a2d18/) |
| `j4c103b` | `JUL0005` | Carme | 8 | 16 | 7206.0 | 2005-03–2024-12 | 0.127″ | 17.12 | [MoonSearch `JUL0005`](https://sso.fullnode.pro/n-sats/jul0005/) |
| `j005c5` | `JML001` (formerly `U1`) | Carme | 8 | 41 | 7128.7 | 2003-02–2022-09 | 0.212″ | 17.57 | [Skydex `JML001`](https://skydex.org/u1-jovian-link) |
| `S039419` | `S039419` (`j03r94a19`) | Pasiphae | 4 | 19 | 5554.7 | 2003-02–2018-05 | 0.305″ | 17.73 | [Skydex (P. Friend)](https://skydex.org/jupiter-irregular-moon-candidate-2003-2011) |
| `jw8120c` | `jw8120c` | Carme | 3 | 11 | 5551.7 | 2003-02–2018-05 | 0.209″ | 17.28 | [Skydex (P. Friend)](https://skydex.org/jupiter-irregular-moon-candidate-2003-2018) |
| `S229424` | `j22r94a24` / `JMRDS12` / `j1c142b` / `j3131c5` | Carme | 4 | 33 | 5613.8 | 2010-09–2026-01 | 0.535″ | 17.62 | This project (ITF + 2011 CFHT; pending review) |
| `j4c0371` | `j3c115a` / `j2055c2` | Ananke (Hermippe) | 4 | 17 | 5646.7 | 2010-07–2025-12 | 0.434″ | 17.30 | This project (ITF + 2010 CFHT; pending review) |
| `j1c0071` | `K705616` / `j1c125a` | Carme | 4 | 12 | 2398.4 | 2018-05–2024-12 | 0.182″ | 18.00 | This project (ITF + 2018 DECam; pending review) |
| `jw14948` | `j2140c6` | Carme | 6 | 29 | 8362.7 | 2003-02–2026-01 | 0.419″ | 17.36 | This project (ITF + 2003 CFHT / 2019–2022 DECam; pending review) |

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
  - **`as07c2b`** (`MLJ03`, Carme group) — https://sso.fullnode.pro/n-sats/mlj03/ — ITF tracklets: `as07c2b`, `j4c3sep`, `j4c1241`, `j1069c4`, `j1152c3`, `j3134c1`, plus archival CFHT/DECam positions (2003, 2010, 2018), 2005–2006 Subaru (`T09`) precoveries, and 2 archival `2017-02-24` Subaru (`T09`) positions from the Dec 25, 2026 MoonSearch update (`9` oppositions, `39` obs).

### 3. Anton Sibilev — *3 candidate irregular satellites of Jupiter — ITF linkages and archival astrometry* (Dec 24, 2026)
- **Post:** https://skydex.org/jupiter-irregulars-itf-2003-2026 · **MoonSearch index:** https://sso.fullnode.pro/n-sats/
- **Jovian candidates:**
  - **`j17W59b`** (`J-FE07F9`, Carme group) — https://sso.fullnode.pro/n-sats/j-fe07f9/ — ITF tracklets: `j17W59b`, `j4c110b` (2021 positions), `j1167c4`, plus 2003, 2010, 2017, 2018, and 2022 archival CFHT/DECam positions.
  - **`J0c6a`** (`JW-174BF7`, Carme group) — https://sso.fullnode.pro/n-sats/jw-174bf7/ — ITF tracklets: `J0c6a`, `K1055c5`, `j1c024a`, plus archival CFHT/DECam positions (2003, 2017) and 7 archival Subaru (`T09`) positions (`2002-01-10/11` and `2017-02-24`) from the Dec 25, 2026 MoonSearch update (`6` oppositions, `27` obs).
  - **`as03c1b`** (`J-A4CE1C`, Carme group) — https://sso.fullnode.pro/n-sats/j-a4ce1c/ — ITF tracklets: `as03c1b`, `j3c017b`, `j4c4sep`, plus 9 archival CFHT/DECam positions (2003, 2010, 2018).

### 4. Anton Sibilev — *MoonSearch III* (Dec 26, 2026)
- **Post:** https://skydex.org/moonsearch-iii-jupiter-2003-2026 · **MoonSearch index:** https://sso.fullnode.pro/n-sats/
- **Jovian candidates:**
  - **`j005c3`** (`JD-E853F0683D`, Carme group) — https://sso.fullnode.pro/n-sats/jd-e853f0683d/ — ITF tracklets: `j005c3` (`2011`), `C3za1Lm` (`2017`), `j2c1161` (`2021`), plus 6 archival 2017 positions (`3` oppositions, `19` obs).
  - **`j4c1201`** (`JW-2D4E47`, Ananke group / Hermippe subgroup) — https://sso.fullnode.pro/n-sats/jw-2d4e47/ — ITF tracklets: `j4c1201` (`2021`), `j1c009a` (`2024`), plus 7 archival 2016–2017 Subaru (`T09`) positions (`4` oppositions, `15` obs).
  - **`j17E21a`** (`JW-56EA46`, Carme group) — https://sso.fullnode.pro/n-sats/jw-56ea46/ — ITF tracklets: `j17E21a` (`2017`), `j1c156a` (`2024`), `j2c037a` (`2024`), plus 20 archival CFHT/DECam/Subaru positions (2003–2018) and 9 unique `2017-03` DECam (`W84`) positions from the local ITF pool (`6` oppositions, `45` obs; the two redundant `2017-02-24` `568` HSC rows are replaced by the re-reduced `T09` positions).
  - **`j4c3seb`** (`J-C1C88A`, Carme group) — https://sso.fullnode.pro/n-sats/j-c1c88a/ — ITF tracklets: `j4c3seb` (`2021`), `j4c0321` (`2021`), `j1151c5` (`2026`), plus 6 archival 2003–2005 CFHT/Subaru positions (`4` oppositions, `18` obs).
  - **`j1c0091`** (`JD-30932A4A89-B`, Carme group) — https://sso.fullnode.pro/n-sats/jd-30932a4a89-b/ — ITF tracklets: `j1c0091` (`2021-09`, `568`, 4 obs), `j1c004a` (`2024-12`, `T09`, 4 obs), plus 29 archival CFHT/DECam/Subaru positions (`2005–2022`; `6` oppositions, `37` obs).
  - **`as02c2b`** (`J-F303DF`, Carme group) — https://sso.fullnode.pro/n-sats/j-f303df/ — ITF tracklets: `as02c2b` (`2011-09`, `304`, 5 obs), `j4c013a` (`2024-12`, `T09`, 4 obs), `j2139c2` (`2026-01`, `269`, 4 obs; `j4c013a` + `j2139c2` pair also listed as a seed by Aditya Singh), plus 9 archival CFHT/DECam positions (`2003–2018`; `7` oppositions, `22` obs).
  - **`j17E18b`** (`MLJ05`, Pasiphae group, Dec 29, 2026 update) — https://sso.fullnode.pro/n-sats/mlj05/ — ITF tracklets: `j17E18b` (`2017-03/04`, `807`/`304`, 6 obs), `j1c044a` (`2024-12`, `T09`, 4 obs), plus 9 archival CFHT/Subaru/DECam positions (`2003–2021`; `6` oppositions, `19` obs; independently linked and recovered on `2019-07-05/06` DECam by this project).
  - **`j4c0041`** (`JQ-6FCE8A2D18`, Carme group, Dec 29, 2026 update) — https://sso.fullnode.pro/n-sats/jq-6fce8a2d18/ — ITF tracklets: `j4c0041` (`2021-09`, `568`, 4 obs), `j2116c1` (`2026-01`, `269`, 4 obs), `j3116c4` (`2026-01`, `269`, 2 obs), plus 9 archival `2003–2011` CFHT MegaCam (`T14`) stacks (`6` oppositions, `19` obs).
  - **`j4c103b`** (`JUL0005`, Carme group, Dec 31, 2026 update) — https://sso.fullnode.pro/n-sats/jul0005/ — ITF tracklet: `j4c103b` (`2024-12`, `T09`, 2 obs), plus 14 archival `2005–2022` Subaru/CFHT/DECam positions (`8` oppositions, `16` obs).

### 5. Matthew Lee — *JML001 · A Jupiter moon candidate recovered in four held-out CFHT images* (Dec 26, 2026)
- **Post:** https://skydex.org/u1-jovian-link · **Data/code:** https://github.com/macrogrants/skydex/tree/main/findings/code/u1-jovian-link
- **Jovian candidate:**
  - **`j005c5`** (`JML001`, formerly `U1`, Carme group) — ITF tracklets: `j005c5` (`2011-10-20/22`, `304`, 5 obs), `jw35003` (`2018-05-12/19`, `807`/`304`, 4 obs), plus 28 archival CFHT/DECam positions (`2003–2022`, `positions.csv`) and 4 held-out `2009-08-22` CFHT MegaCam (`568`) positions (`test_y.csv`; `8` oppositions, `41` obs).

### 6. Paul Friend — *Possible new moons of Jupiter, followed from 2003 to 2018* (Dec 28–31, 2026)
- **Posts:** https://skydex.org/jupiter-irregular-moon-candidate-2003-2011 · https://skydex.org/jupiter-irregular-moon-candidate-2003-2018
- **Jovian candidates:**
  - **`S039419`** (`j03r94a19`, Pasiphae group) — 2010-09-08 CFHT ITF tracklet (`S039419`, 5 pre-Gaia `568` obs; confirmed as `j03r94a19` in Ashton, Beaudoin & Gladman 2020, Table 3), linked and recovered via shift-and-stack across `2003`, `2010`, `2011` (`T14`), and `2018` (`W84`; `4` oppositions, `19` Gaia-DR3-calibrated positions, `2003-02-25`–`2018-05-12`).
  - **`jw8120c`** (Carme group, Dec 31, 2026) — 2-night `2018-04-12/13` Blanco ITF tracklet (`jw8120c`, `807`, 4 obs), linked via Gaia-DR3 shift-and-stack across `2003-02-28`, `2003-03-25/27` (`T14`, 3 frames each), `2017-03-24/26` (`W84`, 9 frames each, up to `17.7σ`), and `2018-05-11/12` (`W84`, 6 frames each; `3` oppositions, `11` obs, `2003-02-28`–`2018-05-12`, `0.209″` 2D RMS; note the author's caveat that the `2003` CFHT combined score `7.9` is only slightly above his best scrambled search `7.2`, though the `2017–2018` orbit predicts `2003` within `7″`).

### 7. This project — 4 additional ITF + archival linkages (Dec 24–29, 2026, pending collaborator review)
- **`S229424`** (`j22r94a24` in Ashton, Beaudoin & Gladman 2020, Table 3; Carme group, 4 oppositions, 33 obs, 2010–2026) — ITF tracklets: `S229424` (`2010-09-08`, `675`/`568`), `JMRDS12` (`2010-10-02`, `T14`), `j1c142b` (`2024-12-02/03`, `T09`), `j3131c5` (`2026-01-19/20/21`, `269`), plus 7 archival `2011-08-05` CFHT MegaCam (`T14`) detections.
- **`j4c0371`** (Ananke group / Hermippe subgroup, 4 oppositions, 17 obs, 2010–2025) — 8 archival `2010-07-08` CFHT MegaCam (`T14`) detections, plus ITF tracklets: `j4c0371` (`2021-09-05/06`, `568`), `j3c115a` (`2024-12-02/03`, `T09`), `j2055c2` (`2025-12-23`, `269`).
- **`j1c0071`** (Carme group, 4 oppositions, 12 obs, 2018–2024) — 2 archival `2018-05-11/12` DECam (`W84`) per-night stack centroids (from 8 + 6 frames), plus ITF tracklets: `j1c0071` (`2021-09-05/06`, `568`), `K705616` (`2022-08-30`, `807` — confirmed distinct from `S/2017 J 12`, separated by `138.3″` on `2022-08-30`), `j1c125a` (`2024-12-02/03`, `T09`).
- **`jw14948`** (Carme group, 6 oppositions, 29 obs, 2003–2026) — ITF tracklets: `jw14948` (`2018-04-12`–`05-18`, `W84`/`807`/`304`, 13 obs), `j2140c6` (`2026-01-19/20/21`, `269`, 4 obs), plus archival `2003-02-28` CFHT MegaPrime (`568`, 3 obs, Gaia-anchored via `692337p`), `2019-07-05/06` DECam (`W84`, 4 obs, `r`/`i`/`g`), `2021-08-30` DECam (`W84`, 1 obs, `VR`), and `2022-08-30/09-02` DECam (`W84`, 4 obs, `VR`).

---

## Astrometry & Fit Notes
- [`data/astrometry/extra_unpublished_moons.mpc`](data/astrometry/extra_unpublished_moons.mpc) contains the combined astrometry for all 25 candidates under their local names (`682` lines, `658` non-blank 80-column MPC records across 25 blocks).
- For **`j17E09a`**, **`j17W29a`**, and **`j17W59b`**, the catalog orbits and 1,000-year mean elements also incorporate additional public MPC ITF observations overlapping those tracklets (bringing their fitted counts to `34`, `40`, and `43` observations, respectively).
- All 24 orbits were independently refit in `JupDynamics` (`DOP853`, common epoch `2025-01-01 00:00 TDB`, `JD 2460676.5`) and integrated for 1,000 years (`2025–3025`) to obtain mean elements.

## Unreviewed Archival Extensions (Published Moons)
The following archival precovery/recovery extensions of previously 2-opposition published moons are included provisionally in [`catalog/`](catalog/) and [`viz/jupiter_jmrd_3d_orbits.html`](viz/jupiter_jmrd_3d_orbits.html), are **unreviewed / pending manual remeasurement**, and are **excluded from the MPC ADES submission package**:
- **`S/2017 J 7`** (Core Ananke subgroup, `2 → 6` oppositions, `18 → 34` obs, `2003-02–2019-09`, `+16` archival CFHT/DECam obs)
- **`S/2021 J 3`** (Core Ananke subgroup, `2 → 5` oppositions, `15 → 21` obs, `2003-12–2022-10`, `+6` archival CFHT/DECam obs)
- **`S/2021 J 5`** (`2 → 5` oppositions, `12 → 24` obs, `2003-12–2022-10`, `+12` archival CFHT/DECam obs)

## Additional Acknowledgments
- **Aditya Singh** — independent recovery of `JMRD258` ([https://skydex.org/jmrd258](https://skydex.org/jmrd258), Dec 17, 2026) and earlier ITF trials overlapping `K705622` / `as07c2b`.
- **Anton Sibilev** — Dec 29, 2026 follow-up adding 5 observations to `S/2021 J 8` (`JMRD265`: 3 `2010-09-12` `J1wc5` `304` ITF positions + 2 `2017-02-24` Subaru HSC `r2` `T09` detections; [Skydex follow-up](https://skydex.org/jmrd-jovian-moons-2001-2026#followup-jmrd265-j1wc5-hsc)).
- **James Mifflin** — Dec 29, 2026 follow-up linking 3 `2010-09-12` Las Campanas (`304`) `J1wc1` ITF positions to `JMRD227` (`32 → 35` obs, `0.211″ → 0.360″` RMS; [Skydex follow-up](https://skydex.org/jmrd-jovian-moons-2001-2026#followup-jmrd227-j1wc1)).
- Observational data originate from the **Minor Planet Center Isolated Tracklet File (ITF)** and public archives of **CFHT/MegaCam** (`T14`), **CTIO Blanco/DECam & Mosaic II** (`W84`, `807`), and **Subaru/HSC & Suprime-Cam** (`T09`, `568`, `269`).

---

## Companion Outer-Planet Candidates (Saturn & Uranus)

Twelve externally published multi-opposition irregular moon candidates for Saturn (`8`) and Uranus (`4`) are plotted in the companion 2D polar atlases ([`viz/saturn_moons_polar.html`](viz/saturn_moons_polar.html), [`viz/uranus_moons_polar.html`](viz/uranus_moons_polar.html)), with raw 80-column MPC astrometry in [`data/astrometry/outer_extra_moons.mpc`](data/astrometry/outer_extra_moons.mpc) (`185` records across 12 blocks) and fit elements, 2025-01-01 osculating elements, and [N-body mean elements](REPLICATION.md#ice-giant-candidate-orbits) from 2025 (1,000 years for Saturn; 100,000 years for Uranus) stored in [`data/orbits/outer_extra_moons.json`](data/orbits/outer_extra_moons.json). The combined `298`-moon outer-planet irregular catalog (Saturn, Uranus, Neptune) is in [`catalog/outer_irregular_moons.csv`](catalog/outer_irregular_moons.csv), [`catalog/outer_irregular_moons.json`](catalog/outer_irregular_moons.json), and [`catalog/OUTER_IRREGULAR_MOONS.md`](catalog/OUTER_IRREGULAR_MOONS.md).

| Planet | Name | Aliases | Group | Opp | Obs | Arc (d) | Date Span | 2D RMS | `H_V` | Primary Public Source(s) |
|---|---|---|---|---:|---:|---:|---|---:|---:|---|
| Saturn | `S8632a` | `S5212b`, `S63277`, `T12873c`, `w525891` | Norse (Skathi) | 4 | 24 | 6854 | 2004-12–2023-09 | 0.390″ | 16.06 | [MPML #42410 (J. Mifflin)](https://groups.io/g/mpml/message/42410) · [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-2004-2023) |
| Saturn | `S5606a` | `S-1567BD`, `S64576`, `T12889`, `Sb285811`, `Sc284810`, `Sq0956kn` | Gallic | 4 | 23 | 6436 | 2006-01–2023-08 | 0.316″ | 16.35 | [Skydex (A. Sibilev)](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `S-1567BD`](https://sso.fullnode.pro/n-sats/s-1567bd/) |
| Saturn | `w525905` | `S-D9FEAB`, `Sz145312`, `Sk245417`, `Sl246422` | Norse (Mundilfari) | 4 | 13 | 6025 | 2007-03–2023-09 | 0.223″ | 16.64 | [Skydex (A. Sibilev)](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch `S-D9FEAB`](https://sso.fullnode.pro/n-sats/s-d9feab/) |
| Saturn | `Sr385319` | — | Norse (Mundilfari) | 6 | 17 | 6854.0 | 2004-12–2023-09 | 0.188″ | 16.91 | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-2019-2023) |
| Saturn | `Sa325214` | — | Norse (Mundilfari) | 7 | 14 | 6859.8 | 2005-01–2023-10 | 0.195″ | 16.66 | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-b-2005-2023) |
| Saturn | `Sn015721` | — | Norse (Mundilfari) | 5 | 9 | 6850.9 | 2004-12–2023-09 | 0.159″ | 16.59 | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-c-2004-2023) |
| Saturn | `Sk335617` | `S-6F39B6`, `n315720` | Gallic | 4 | 16 | 1567.8 | 2019-07–2023-10 | 0.257″ | 16.85 | [MoonSearch `S-6F39B6`](https://sso.fullnode.pro/n-sats/s-6f39b6/) |
| Saturn | `k065418` | `S-5C5D4E`, `n065621`, `Sn065621` | Norse (Mundilfari) | 3 | 14 | 1568.8 | 2019-07–2023-10 | 0.287″ | 16.84 | [MoonSearch `S-5C5D4E`](https://sso.fullnode.pro/n-sats/s-5c5d4e/) |
| Uranus | `u24108b` | `D101` | Caliban | 2 | 10 | 5937 | 2008-09–2024-12 | 0.092″ | 14.71 | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24112b` | — | Caliban | 4 | 14 | 7384 | 2004-09–2024-12 | 0.137″ | 14.51 | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24112c` | — | Other Retrograde | 4 | 13 | 7384 | 2004-09–2024-12 | 0.165″ | 14.81 | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24116a` | — | Other Retrograde | 5 | 18 | 7417 | 2004-09–2025-01 | 0.140″ | 14.51 | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |

Published satellite mean elements and physical parameters for **Saturn** (`293`), **Uranus** (`29`), and **Neptune** (`16`) come from the [JPL SSD planetary satellite tables](https://ssd.jpl.nasa.gov/sats/elem/) ([physical parameters](https://ssd.jpl.nasa.gov/sats/phys_par/)) and Scott Sheppard’s satellite pages ([Saturn](https://sites.google.com/carnegiescience.edu/sheppard/moons/saturnmoons), [Uranus](https://sites.google.com/carnegiescience.edu/sheppard/moons/uranusmoons), [Neptune](https://sites.google.com/carnegiescience.edu/sheppard/moons/neptunemoons)). Saturn Norse subgroup inclination cuts (`Kari`, `Mundilfari`, `Phoebe`) follow Ashton et al. (2025, PSJ, [`10.3847/PSJ/ae1d62`](https://doi.org/10.3847/PSJ/ae1d62)), with the low-`i` ≤ 151.7° tail split at 148° into `Narvi` and `Skathi`.

### Extended Published Saturn Moons (ITF & Archival Precovery Refits)
Eleven published short-arc Saturn irregulars — five long-arc (`17.7–18.8 yr`, `2004–2023`) linkages of unassociated MPC ITF tracklets (plus Gaia-DR3-remeasured Subaru positions and CFHT stacks for `S/2023 S 7` / `S/2023 S 22` by Paul Friend and `S/2023 S 23` by Anton Sibilev) and six archival `2019–2021` CFHT/MegaPrime (`T14`) Gaia-DR3 shift-and-stack precovery extensions from this repo — were refit in `DOP853` and integrated for 1,000 years (`2025–3025`) under `saturn_refits` in [`data/orbits/outer_extra_moons.json`](data/orbits/outer_extra_moons.json). Combined 80-column MPC astrometry is in [`data/astrometry/saturn_published_extensions.mpc`](data/astrometry/saturn_published_extensions.mpc) (`203` records across 11 blocks):
- **`S/2023 S 48`** (`SK23S480`, Norse / Mundilfari; `1 → 4` oppositions, `9 → 18` obs, `2004-12-12–2023-10-17`, `0.465″` 2D RMS) — linked ITF tracklets: `S8543a` (`2004-12`, `568`), `w52591n` (`2007-03`, `568`), `Sd385118` (`2021-07`, `T14`).
- **`S/2019 S 32`** (`SK19S320`, Inuit / Siarnaq; `2 → 4` oppositions, `14 → 28` obs, `2004-12-12–2023-10-18`, `0.589″` 2D RMS) — linked ITF tracklets: `S8637b` (`2004-12`, `568`), `S5212c` (`2005-01`, `568`), `T09655` (`2007-01-17` only, `568`; the 6 zig-zagging `2007-01-16` RA lines are excluded), `T525880` (`2007-03`, `568`).
- **`S/2023 S 7`** (`SK23S070`, Inuit / Kiviuq; `1 → 5` oppositions, `12 → 22` obs, `2004-12-12–2023-10-17`, `0.238″` 2D RMS) — linked ITF tracklets: `S8562a` (`2004-12`, `568`), `T09679` (`2007-01`, `568`), plus `2019–2020` CFHT stacks ([Skydex (P. Friend)](https://skydex.org/s-2023-s-7-s-22-2004-2020-sightings)).
- **`S/2023 S 22`** (`SK23S220`, Inuit / Siarnaq; `1 → 3` oppositions, `10 → 17` obs, `2004-12-12–2023-10-13`, `0.141″` 2D RMS) — linked ITF tracklets: `S8642a` (`2004-12`, `568`), `S8642ax` (`2005-01`, `568`), plus `2020` CFHT stacks ([Skydex (P. Friend)](https://skydex.org/s-2023-s-7-s-22-2004-2020-sightings)).
- **`S/2023 S 23`** (`SK23S230`, Norse / Mundilfari; `1 → 3` oppositions, `11 → 17` obs, `2006-02-01–2023-10-18`, `0.180″` 2D RMS; tentative pending a 4th season) — linked ITF tracklet: `S64574` (`2006-02`, `T09`, 4 remeasured Subaru positions), plus 2 `2020-06-27/28` CFHT stacks (`T14`; [Skydex (A. Sibilev)](https://skydex.org/jupiter-saturn-itf-2003-2026#followup-s2023-s23-subaru-cfht)).
- **`S/2023 S 16`** (`SK23S160`, Norse / Mundilfari; `1 → 4` oppositions, `9 → 17` obs, `2019-07-04–2023-10-17`, `0.226″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2019-07-04`, `2020-06-29`, `2020-07-24`, and `2021-07-09`.
- **`S/2023 S 18`** (`SK23S180`, Gallic; `1 → 4` oppositions, `15 → 20` obs, `2019-07-03–2023-10-17`, `0.248″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2019-07-03`, `2019-07-04`, `2020-06-24`, and `2021-07-09`.
- **`S/2023 S 32`** (`SK23S320`, Norse / Mundilfari; `1 → 3` oppositions, `11 → 16` obs, `2019-07-04–2023-10-16`, `0.291″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2019-07-04`, `2021-07-08`, and `2021-07-10`.
- **`S/2023 S 34`** (`SK23S340`, Norse / Mundilfari; `1 → 3` oppositions, `12 → 16` obs, `2019-07-03–2023-10-17`, `0.198″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2019-07-03`, `2019-08-22`, and `2021-07-09`.
- **`S/2023 S 45`** (`SK23S450`, Norse / Mundilfari; `1 → 3` oppositions, `12 → 16` obs, `2020-07-24–2023-10-17`, `0.265″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2020-07-24` and `2021-07-09`.
- **`S/2023 S 46`** (`SK23S460`, Norse / Narvi; `1 → 2` oppositions, `12 → 16` obs, `2020-06-24–2023-10-16`, `0.246″` 2D RMS) — archival CFHT/MegaPrime (`T14`) shift-and-stack precoveries on `2020-06-24` and `2020-06-29`.

### Extended Published Uranus Moons (Archival Precovery Refits)
One published Uranus irregular moon was extended by 13 years via Gaia-DR3-calibrated archival Subaru Suprime-Cam precovery, propagated to `2025-01-01 TDB`, and integrated for 100,000 years (`300,000` samples) under `uranus_refits` in [`data/orbits/outer_extra_moons.json`](data/orbits/outer_extra_moons.json). Combined 80-column MPC astrometry is in [`data/astrometry/uranus_published_extensions.mpc`](data/astrometry/uranus_published_extensions.mpc) (`20` records):
- **`S/2023 U 1`** (`SK23U010`, `ura23c5`, Caliban group; `3 → 5` oppositions, `13 → 20` obs, `2008-09-01–2025-10-23`, `6,261.0 d`, `0.336″` 2D RMS) — 3 September 2008 Subaru Suprime-Cam (`T09`) precoveries (196 exposures) plus 4 December 2024 MPC Subaru observations ([Skydex (J. Mifflin)](https://skydex.org/s2023-u1-subaru-2008) · [MPML #122683705](https://groups.io/g/mpml/topic/122683705)).

