# External Public Moon Candidate Sources

This document attributes the **63 additional multi-opposition Jovian irregular moon candidates** discovered or linked by other researchers and shared publicly, plus **four additional ITF + archival linkages** found in this project (`S229424`, `j4c0371`, `j1c0071`, `jw14948`; pending collaborator review). They are included in:

- **Orbit explorer (marked with squares `■`):** [`viz/jupiter_jmrd_3d_orbits.html`](viz/jupiter_jmrd_3d_orbits.html) (both 3D Orbits and 2D Polar Atlas)
- **Astrometry copy:** [`data/astrometry/extra_unpublished_moons.mpc`](data/astrometry/extra_unpublished_moons.mpc) (`1493` lines, `1427` records, `67` blocks, 80-column MPC format)
- **Catalog & 1,000-yr mean elements:** [`catalog/`](catalog/) ([`multi_opp_moons_catalog.csv`](catalog/multi_opp_moons_catalog.csv), [`multi_opp_moons_catalog.json`](catalog/multi_opp_moons_catalog.json), [`mean_elements_1000yr.csv`](catalog/mean_elements_1000yr.csv), [`mean_elements_1000yr.json`](catalog/mean_elements_1000yr.json), [`MEAN_ELEMENTS_1000YR.md`](catalog/MEAN_ELEMENTS_1000YR.md))

---

## Summary Table (67 Candidates)

Local names use the earliest ITF tracklet by matching observation time, excluding archival precoveries. The [crosswalk](catalog/TRACKLET_CROSSWALK.md) keeps all `EMv` designations as public aliases. `JMRDS07` and `JMRDS27` are survey tracklet names here, not changes in discovery credit. `as09c2b` and `S229424` were previously listed as `K1054c1` and `JMRDS12`, respectively.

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
| `J4c8` | `JUL0005` / `EMv15` | Carme | 8 | 36 | 7206.0 | 2005-03–2024-12 | 0.281″ | 17.28 | [MoonSearch `JUL0005`](https://sso.fullnode.pro/n-sats/jul0005/) · [Skydex (E. M. Magvas)](https://skydex.org/jupiter-twelve-moons-longer-paths) |
| `j005c5` | `JML001` (formerly `U1`) | Carme | 8 | 41 | 7128.7 | 2003-02–2022-09 | 0.212″ | 17.57 | [Skydex `JML001`](https://skydex.org/u1-jovian-link) |
| `S039419` | `S039419` (`j03r94a19`) | Pasiphae | 4 | 19 | 5554.7 | 2003-02–2018-05 | 0.305″ | 17.73 | [Skydex (P. Friend)](https://skydex.org/jupiter-irregular-moon-candidate-2003-2011) |
| `jw8120c` | `jw8120c` / `EMv11` | Carme | 6 | 27 | 7566.7 | 2001-12–2022-08 | 0.172″ | 17.07 | [Skydex (P. Friend)](https://skydex.org/jupiter-irregular-moon-candidate-2003-2018) · [Skydex (E. M. Magvas)](https://skydex.org/jupiter-twelve-moons-longer-paths) |
| `S229424` | `j22r94a24` / `JMRDS12` / `j1c142b` / `j3131c5` | Carme | 4 | 33 | 5613.8 | 2010-09–2026-01 | 0.535″ | 17.62 | This project (ITF + 2011 CFHT; pending review) |
| `j4c0371` | `j3c115a` / `j2055c2` | Ananke (Hermippe) | 4 | 17 | 5646.7 | 2010-07–2025-12 | 0.434″ | 17.30 | This project (ITF + 2010 CFHT; pending review) |
| `j1c0071` | `K705616` / `j1c125a` | Carme | 4 | 12 | 2398.4 | 2018-05–2024-12 | 0.182″ | 18.00 | This project (ITF + 2018 DECam; pending review) |
| `jw14948` | `j2140c6` | Carme | 6 | 29 | 8362.7 | 2003-02–2026-01 | 0.419″ | 17.36 | This project (ITF + 2003 CFHT / 2019–2022 DECam; pending review) |
| `j2c0091` | `EMv9` | Carme | 5 | 16 | 4016.0 | 2010-09–2021-09 | 0.252″ | 17.70 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `S1011322` | `EMv10` | Carme | 6 | 21 | 5200.2 | 2010-09–2024-12 | 0.256″ | 17.64 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `EJc0059` | `EMv12` | Carme | 6 | 23 | 7953.1 | 2003-02–2024-12 | 0.199″ | 16.96 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c032a` | `EMv13` | Himalia | 6 | 18 | 8393.0 | 2001-12–2024-12 | 0.167″ | 17.17 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j2067c4` | `EMv14` | Carme | 5 | 20 | 8362.7 | 2003-02–2026-01 | 0.179″ | 17.32 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `K540424` | `EMv16` | Pasiphae | 6 | 20 | 8395.0 | 2001-12–2024-12 | 0.187″ | 17.31 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `jcc8sep` | `EMv17` | Ananke (Core Ananke) | 5 | 22 | 2447.8 | 2017-03–2023-12 | 0.242″ | 17.57 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j2139c8` | `EMv18` | Carme | 6 | 20 | 7620.6 | 2005-03–2026-01 | 0.160″ | 17.42 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j1069c3` | `EMv19` | Carme | 5 | 20 | 8334.9 | 2003-02–2025-12 | 0.146″ | 17.30 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c005a` | `EMv20` | Pasiphae | 5 | 18 | 8362.2 | 2002-01–2024-12 | 0.134″ | 17.51 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c1551` | `EMv21` / `D170019` | Pasiphae | 9 | 25 | 8395.0 | 2001-12–2024-12 | 0.149″ | 17.46 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) · [MoonSearch (Anton Sibilev)](https://skydex.org/jupiter-forty-one-moon-candidates#followup-moonsearch-five-jupiter-arcs) |
| `j4c1121` | `EMv22` | Ananke (Core Ananke) | 4 | 14 | 4398.1 | 2009-08–2021-09 | 0.171″ | 17.67 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c116a` | `EMv23` | Carme | 4 | 14 | 4870.0 | 2011-08–2024-12 | 0.151″ | 17.52 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `K705520` | `EMv24` | Carme | 3 | 10 | 1984.9 | 2017-03–2022-08 | 0.184″ | 17.51 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c124b` | `EMv25` / `DW70010` | Ananke (Core Ananke) | 7 | 25 | 8362.2 | 2002-01–2024-12 | 0.138″ | 17.56 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) · [MoonSearch (Anton Sibilev)](https://skydex.org/jupiter-forty-one-moon-candidates#followup-moonsearch-five-jupiter-arcs) |
| `j18W28c` | `EMv26` / `DW70005` | Carme | 8 | 25 | 7953.1 | 2003-02–2024-12 | 0.239″ | 17.47 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) · [MoonSearch (Anton Sibilev)](https://skydex.org/jupiter-forty-one-moon-candidates#followup-moonsearch-five-jupiter-arcs) |
| `j4c100b` | `EMv27` | Ananke (Core Ananke) | 4 | 12 | 4869.0 | 2011-08–2024-12 | 0.171″ | 18.01 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j3135c1` | `EMv28` | Ananke (Hermippe) | 5 | 14 | 8384.8 | 2003-02–2026-01 | 0.144″ | 17.73 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c0161` | `EMv29` | Carpo | 4 | 16 | 7208.9 | 2001-12–2021-09 | 0.184″ | 17.46 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `S2911225` | `EMv30` | Carme | 4 | 15 | 5200.2 | 2010-09–2024-12 | 0.288″ | 18.14 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j3c132a` | `EMv31` | Pasiphae | 5 | 12 | 7950.2 | 2003-02–2024-12 | 0.106″ | 17.87 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c119a` | `EMv32` | Carme | 5 | 14 | 5262.0 | 2010-07–2024-12 | 0.188″ | 18.03 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c113a` | `EMv33` | Carme | 6 | 14 | 7953.1 | 2003-02–2024-12 | 0.208″ | 17.64 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c036a` | `EMv34` | Carme | 4 | 12 | 7950.2 | 2003-02–2024-12 | 0.203″ | 18.02 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j4c105b` | `EMv35` | Carme | 6 | 14 | 8394.0 | 2001-12–2024-12 | 0.224″ | 17.63 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `118a12` | `EMv36` / `U110016` | Carme | 6 | 33 | 7570.6 | 2001-12–2022-09 | 0.249″ | 16.74 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) · [MoonSearch (Anton Sibilev)](https://skydex.org/jupiter-forty-one-moon-candidates#followup-moonsearch-five-jupiter-arcs) |
| `j1c101a` | `EMv44` | Carpo | 5 | 10 | 8362.2 | 2002-01–2024-12 | 0.160″ | 17.50 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `JMRDS27` | `EMv45` | Pasiphae | 7 | 20 | 8807.7 | 2001-12–2026-01 | 0.171″ | 17.44 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j1c1131` | `EMv46` / `D170025` | Pasiphae | 4 | 27 | 6765.0 | 2003-02–2021-09 | 0.136″ | 16.93 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) · [MoonSearch (Anton Sibilev)](https://skydex.org/jupiter-forty-one-moon-candidates#followup-moonsearch-five-jupiter-arcs) |
| `j4c040a` | `EMv48` | Pasiphae | 4 | 14 | 8395.0 | 2001-12–2024-12 | 0.210″ | 17.43 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `S339822` | `EMv49` | Carme | 6 | 18 | 7207.0 | 2005-03–2024-12 | 0.279″ | 18.14 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `K1047c8` | `EMv50` | Pasiphae | 7 | 20 | 8806.6 | 2001-12–2026-01 | 0.220″ | 17.46 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j3c103a` | `EMv51` | Carme | 5 | 14 | 8395.1 | 2001-12–2024-12 | 0.175″ | 17.91 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j1c017a` | `EMv52` | Carme | 6 | 18 | 7953.1 | 2003-02–2024-12 | 0.155″ | 17.54 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `JMRDS07` | `EMv53` | Carme | 5 | 21 | 5176.2 | 2010-10–2024-12 | 0.268″ | 17.64 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j3c0451` | `EMv54` | Pasiphae | 6 | 16 | 8362.3 | 2002-01–2024-12 | 0.190″ | 17.40 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `S119926` | `EMv55` | Pasiphae | 5 | 13 | 8392.1 | 2001-12–2024-12 | 0.263″ | 17.62 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j1c034a` | `EMv56` | Carme | 4 | 16 | 7951.2 | 2003-02–2024-12 | 0.144″ | 17.49 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `S2711826` | `EMv57` | Carme | 4 | 13 | 5200.2 | 2010-09–2024-12 | 0.351″ | 18.17 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j1c130a` | `EMv63` | Carme | 5 | 16 | 8363.3 | 2002-01–2024-12 | 0.244″ | 17.72 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j2c016b` | `EMv66` | Ananke (Core Ananke) | 4 | 18 | 2838.9 | 2017-02–2024-12 | 0.167″ | 17.62 | [Skydex (E. M. Magvas)](https://skydex.org/jupiter-forty-one-moon-candidates) |
| `j3124c3` | `EMv81` | Himalia | 5 | 12 | 8363.8 | 2003-02–2026-01 | 0.223″ | 17.53 | [Skydex (Eric Magvas)](https://skydex.org/jupiter-moon-candidate-emv81) |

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
  - **`J4c8`** (formerly `j4c103b`, `JUL0005`, Carme group, Dec 31, 2026 update) — https://sso.fullnode.pro/n-sats/jul0005/ — Original linkage: `j4c103b` (`2024-12`, `T09`, 2 obs) plus 14 archival `2005–2022` Subaru/CFHT/DECam positions. The joint fit adds 14 `EMv15` positions and six `J4c8` observations (`2010-09`, `304`), for 36 observations at eight oppositions.

### 5. Matthew Lee — *JML001 · A Jupiter moon candidate recovered in four held-out CFHT images* (Dec 26, 2026)
- **Post:** https://skydex.org/u1-jovian-link · **Data/code:** https://github.com/macrogrants/skydex/tree/main/findings/code/u1-jovian-link
- **Jovian candidate:**
  - **`j005c5`** (`JML001`, formerly `U1`, Carme group) — ITF tracklets: `j005c5` (`2011-10-20/22`, `304`, 5 obs), `jw35003` (`2018-05-12/19`, `807`/`304`, 4 obs), plus 28 archival CFHT/DECam positions (`2003–2022`, `positions.csv`) and 4 held-out `2009-08-22` CFHT MegaCam (`568`) positions (`test_y.csv`; `8` oppositions, `41` obs).

### 6. Paul Friend — *Possible new moons of Jupiter, followed from 2003 to 2018* (Dec 28–31, 2026)
- **Posts:** https://skydex.org/jupiter-irregular-moon-candidate-2003-2011 · https://skydex.org/jupiter-irregular-moon-candidate-2003-2018
- **Jovian candidates:**
  - **`S039419`** (`j03r94a19`, Pasiphae group) — 2010-09-08 CFHT ITF tracklet (`S039419`, 5 pre-Gaia `568` obs; confirmed as `j03r94a19` in Ashton, Beaudoin & Gladman 2020, Table 3), linked and recovered via shift-and-stack across `2003`, `2010`, `2011` (`T14`), and `2018` (`W84`; `4` oppositions, `19` Gaia-DR3-calibrated positions, `2003-02-25`–`2018-05-12`).
  - **`jw8120c`** (Carme group, Dec 31, 2026) — 2-night `2018-04-12/13` Blanco ITF tracklet (`jw8120c`, `807`, 4 obs), linked via Gaia-DR3 shift-and-stack across `2003-02-28`, `2003-03-25/27` (`T14`, 3 frames each), `2017-03-24/26` (`W84`, 9 frames each, up to `17.7σ`), and `2018-05-11/12` (`W84`, 6 frames each; `3` oppositions, `11` obs, `2003-02-28`–`2018-05-12`, `0.209″` 2D RMS; note the author's caveat that the `2003` CFHT combined score `7.9` is only slightly above his best scrambled search `7.2`, though the `2017–2018` orbit predicts `2003` within `7″`).

### 7. This project — 4 additional ITF + archival linkages (Dec 24–29, 2026)
- **`S229424`** (`j22r94a24` in Ashton, Beaudoin & Gladman 2020, Table 3; Carme group, 4 oppositions, 33 obs, 2010–2026) — ITF tracklets: `S229424` (`2010-09-08`, `675`/`568`), `JMRDS12` (`2010-10-02`, `T14`), `j1c142b` (`2024-12-02/03`, `T09`), `j3131c5` (`2026-01-19/20/21`, `269`), plus 7 archival `2011-08-05` CFHT MegaCam (`T14`) detections.
- **`j4c0371`** (Ananke group / Hermippe subgroup, 4 oppositions, 17 obs, 2010–2025) — 8 archival `2010-07-08` CFHT MegaCam (`T14`) detections, plus ITF tracklets: `j4c0371` (`2021-09-05/06`, `568`), `j3c115a` (`2024-12-02/03`, `T09`), `j2055c2` (`2025-12-23`, `269`).
- **`j1c0071`** (Carme group, 4 oppositions, 12 obs, 2018–2024) — 2 archival `2018-05-11/12` DECam (`W84`) per-night stack centroids (from 8 + 6 frames), plus ITF tracklets: `j1c0071` (`2021-09-05/06`, `568`), `K705616` (`2022-08-30`, `807` — confirmed distinct from `S/2017 J 12`, separated by `138.3″` on `2022-08-30`), `j1c125a` (`2024-12-02/03`, `T09`).
- **`jw14948`** (Carme group, 6 oppositions, 29 obs, 2003–2026) — ITF tracklets: `jw14948` (`2018-04-12`–`05-18`, `W84`/`807`/`304`, 13 obs), `j2140c6` (`2026-01-19/20/21`, `269`, 4 obs), plus archival `2003-02-28` CFHT MegaPrime (`568`, 3 obs, Gaia-anchored via `692337p`), `2019-07-05/06` DECam (`W84`, 4 obs, `r`/`i`/`g`), `2021-08-30` DECam (`W84`, 1 obs, `VR`), and `2022-08-30/09-02` DECam (`W84`, 4 obs, `VR`).

---

### 8. Eric Michael Magvas — two Skydex reports (Dec 31, 2026)

- [41 candidate moons](https://skydex.org/jupiter-forty-one-moon-candidates) · [ADES positions, tracklets and orbits](https://github.com/dexes-org/skydex/tree/9f172ae/findings/code/jupiter-forty-one-moon-candidates). The joint fits use **454 of 476 Magvas positions** and **230 tracklet positions**: 215 of the 218 positions from the 57 matches reported as comparisons, plus 15 supplemental measurements (below).
- [Twelve recoveries](https://skydex.org/jupiter-twelve-moons-longer-paths) · [ADES positions, published identities and orbits](https://github.com/dexes-org/skydex/tree/51fa846/findings/code/jupiter-twelve-moons-longer-paths). Ten JMRD orbits enter the multi-opposition catalog. The two earlier candidates retain their discovery credits. `J4c8` was previously named `j4c103b` for its 2024 observations. These are candidates pending MPC review, not official designations.

| Magvas | Catalog name | Other published IDs | Additional ITF matches (tracklet positions fitted / total) |
|---|---|---|---|
| `EMv11` | `jw8120c` | — | — |
| `EMv15` | `J4c8` | `JUL0005` / `j4c103b` | `J4c8` (6/6) |
| `EMv37` | `JMRD302` | — | `K705508` (4/4) |
| `EMv38` | `JMRD203` | — | `j1c010a` (4/4) |
| `EMv39` | `JMRD251` | `JMRD206` / `S03B008` | `j3c130a` (4/4) / `as09c6c` (3/3) / `S85180` (0/4) |
| `EMv40` | `JMRD303` | — | `j1c040a` (4/4) |
| `EMv41` | `JMRD201` | — | — |
| `EMv47` | `JMRDS49` | — | `j4c1101` (3/3) / `S2011225` (3/4) |
| `EMv60` | `JMRD214` | `S02B003` | `j1133c8` (4/4) / `S3511526` (4/4) |
| `EMv61` | `JMRD231` | `S03B005` | `j1c137c` (2/2) / `JMRDS10` (5/5) |
| `EMv64` | `JMRD304` | `JMRD216` | `j4c016a` (4/4) |
| `EMv67` | `JMRD243` | — | `j4c114a` (4/4) / `S85279b` (0/4) |

The last column lists 16 additional Gemini-assisted matches checked locally against the catalog orbits, separate from the 57 comparisons in Magvas’s first report. All 63 positions were within 1.4″ of the pre-refit predictions. The joint fits use **54 tracklet measurements**: 48 for nine JMRDs and six for `J4c8`. We retained the original JMRD `T09` measurements for the eight 2003 Subaru repeats (`S85180`, `S85279b`) and the original `T14` position for one `S2011225` repeat. The catalog’s `ext_sources` counts fitted tracklet positions, not the net increase in observations.

**ITF search and joint fits for the 41 candidates.** We projected all 53 pre-update orbits against the [MPC ITF](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) (2026-12-31 23:27 UTC, SHA-256 `00510a2edc7ae36104bdda1035184537de5ad69913b46f2355345b880f3cf24b`). We screened a wide field around Jupiter without a velocity cut, then calculated topocentric residuals for 64,847 observations, excluding 40 SOHO rows without spacecraft offsets. We repeated the search after fitting. We also checked earlier regional files, the project’s Dec 22 compilation and supplementary MPC observations. These are proposed linkages, not MPC identifications.

- The live file adds `JMRDS27` = `EMv45` = `j1134c1` (five CFHT positions within 0.46″). We use all five in place of the two overlapping Magvas stacks. We also use all nine `JMRDS07` positions, both `K705520` positions and the full `EJc0059`, `LyJ1801`, `S339822` and `S119926` matches.
- `jcc8sep` contributes September 5, 2021 only; September 3 misses by 41″. `K1047c8` contributes October 15, 2022 only; October 16 misses by 1.9″. `118a12` refers to the 2003 observations only. The December 2024 track for `EMv66` is `j2c016b` in the current ITF, not the reused `j2c016a` label in the older compilation.
- Three [Ashton, Beaudoin & Gladman (2020), Table A1](https://doi.org/10.3847/PSJ/abad95) CFHT matches appear in the project compilation and MPC WAMO records but not the downloaded ITF: `S1011322` = `EMv10`, `S2911225` = `EMv30`, `S2711826` = `EMv57`. We use all seven positions, four of which replace overlapping stack measurements.
- The Dec 22 compilation supplies two more `j18W28c` positions (May 11–12, 2018, W84) and the isolated `j3c036c` measurement (December 3, 2024, T09). The latter completes the `j4c036c` sequence for `S1011322` and was within 0.07″ before fitting. We rejected the May 17 `jw14908` pair near `JMRDS07`: offsets near 3″ and a joint RMS of 0.88″ versus 0.16″ without it in the original screening fit.

**Choosing measurements.** When an accepted tracklet and a Magvas reduction share a frame, we use the tracklet, except for pre-2018 Sheppard astrometry, which can be offset by about 1″. This is not a general date cut: the 2010 Ashton et al. CFHT survey and JMRD measurements are distinct from Sheppard’s. We checked individual exposure times within two seconds, including `807`/`W84` at Blanco and the Maunakea `568`/`T09`/`T14` station codes, using the [first](https://github.com/dexes-org/skydex/blob/9f172ae/findings/code/jupiter-forty-one-moon-candidates/images.csv) and [second](https://github.com/dexes-org/skydex/blob/51fa846/findings/code/jupiter-twelve-moons-longer-paths/images.csv) exposure lists. A stack is dropped if any contributing frame overlaps, even when its reference time differs. Adjacent measurements may still have correlated errors.

The [replacement table](data/astrometry/itf_replacements.csv) pairs each superseded position with the fitted tracklet position(s) by station and MPC80 columns 16–56. Across both reports we removed 31 Magvas reductions (22 + 9) in favor of 51 tracklet positions; nine of those positions were already fitted. The twelve recoveries already excluded 25 repeats, so **132 of 166 Magvas positions** remain: 102 for JMRD, 16 for `jw8120c` and 14 for `J4c8`. The five disputed 2003-02-12 positions for `JMRD231`/`JMRD243` remain excluded.

**Processing.** We combined nightly `trkSub` suffixes, converted UTC and coordinates to MPC80 precision and `Sr` to `r`, and kept the per-axis errors of retained measurements in `ades_uncertainties.csv`. Errors from retired stacks are not assigned to their replacements.

The local fits use the published ICRF states as initial guesses for full-arc N-body correction to the catalog epoch, not the published 2017 elements as 2025 elements. The ten JMRD fits also reproduce via Stage 5 without those seeds. The report leaves `EMv29` and `EMv44` ungrouped. This catalog places both in Carpo alongside Valetudo, Carpo, `S/2018 J 4` and `JMRD210`. `EMv17`, `EMv22`, `EMv25`, `EMv27` and `EMv66` fall within the catalog’s Core Ananke mean-inclination range. `EMv28` (`j3135c1`) belongs to Hermippe. `JMRD251` (`EMv39`) and `JMRD263` form the Iocaste subgroup with Iocaste.

**Cautions from the reports.** The original `EMv17` and `EMv66` arcs covered only 2017–19; the joint fits extend to 2023 and 2024 respectively. `EMv40` and `EMv41` need 2018 to distinguish orbit solutions. The author’s Dec 31 notes flag `EMv44` (2003-02-28), `EMv53` (2010-10-02), `EMv60` (2019-09-01) and the first `EMv66` position on 2018-04-13. The `EMv53` stacks are replaced by `JMRDS07` positions; the other flagged measurements are retained as published.

## Astrometry & Fit Notes
- [`data/astrometry/extra_unpublished_moons.mpc`](data/astrometry/extra_unpublished_moons.mpc) contains the combined astrometry for all 67 candidates under their local names (`1493` lines, `1427` non-blank 80-column MPC records across 67 blocks).
- For **`j17E09a`**, **`j17W29a`**, and **`j17W59b`**, the catalog orbits and 1,000-year mean elements also incorporate additional public MPC ITF observations overlapping those tracklets (bringing their December 2026 fitted counts to `34`, `40`, and `43` observations, respectively).
- All 67 orbits were fit locally (common epoch `2025-01-01 00:00 TDB`, `JD 2460676.5`) and integrated for 1,000 years (`2025–3025`) to obtain mean elements.

## Additional Archival Extensions (Published Moons)

These three archival extensions have been reviewed and are considered reasonably secure. The [catalog](catalog/) and [orbit viewer](viz/jupiter_jmrd_3d_orbits.html) use the extended arcs. The additional observations remain outside the MPC ADES submission package.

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

