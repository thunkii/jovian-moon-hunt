# Outer-Planet Irregular Moon Catalog — Saturn, Uranus & Neptune (`298` Moons)

- **Totals:** `276` Saturn (`268` published + `8` extra public) · `14` Uranus (`10` published + `4` extra public) · `8` Neptune (`8` published + `0` extra public). Regular moons (`Major` / `Inner`) are excluded.
- **Published moons (`286`):** Mean elements from [JPL SSD](https://ssd.jpl.nasa.gov/sats/elem/) (`ecliptic` frame; `Phoebe` Laplace) and reference sizes/discovery years from JPL SSD [physical parameters](https://ssd.jpl.nasa.gov/sats/phys_par/) and Scott Sheppard's satellite tables. `i_porb` is the secular average inclination relative to the host planet's orbital plane. Saturn Norse subgroups (`Kari`, `Mundilfari`, `Phoebe`) follow Ashton et al. (2025, PSJ, [`10.3847/PSJ/ae1d62`](https://doi.org/10.3847/PSJ/ae1d62)), with the low-`i` ≤ 151.7° tail split at 148° into `Narvi` and `Skathi`.
- **Sizes:** `D` is diameter and `R` is radius. For published irregulars of Saturn and Uranus with reference radius below 10 km, use Sheppard’s absolute magnitude or, where absent, estimate `H_V` from MPC `SatObs.txt.gz` photometry. Sizes assume 4% geometric albedo. Two decimals indicate rounding, not measurement accuracy.
- **Extra public candidates (`12`):** N-body means from 2025-01-01 TDB (`JD 2460676.5`; Saturn: `1,000` years; Uranus: `100,000` years) integrated in the Sun+Inner, Jupiter, Saturn, Uranus, Neptune system (source orbits in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json); credits in [`SOURCES.md`](../SOURCES.md)).
- **Machine-readable files:** [`outer_irregular_moons.csv`](outer_irregular_moons.csv) · [`outer_irregular_moons.json`](outer_irregular_moons.json)
- **Extended published Saturn moons (`11`):** Five long-arc ITF precoveries — `S/2023 S 48` (`1 → 4` opp, `18` obs, `2004-12–2023-10`, `0.465″` RMS), `S/2019 S 32` (`2 → 4` opp, `28` obs, `2004-12–2023-10`, `0.589″` RMS, excluding the 6 zig-zagging `2007-01-16` lines of `T09655`), Paul Friend's Skydex precoveries for `S/2023 S 7` (`1 → 5` opp, `22` obs, `2004-12–2023-10`, `0.238″` RMS) and `S/2023 S 22` (`1 → 3` opp, `17` obs, `2004-12–2023-10`, `0.141″` RMS), and Anton Sibilev's tentative Skydex extension for `S/2023 S 23` (`1 → 3` opp, `17` obs, `2006-02–2023-10`, `0.180″` RMS; pending a 4th season) — plus six archival CFHT/MegaPrime shift-and-stack precoveries from this repo: `S/2023 S 16` (`1 → 4` opp, `17` obs, `2019-07–2023-10`, `0.226″` RMS), `S/2023 S 18` (`1 → 4` opp, `20` obs, `2019-07–2023-10`, `0.248″` RMS), `S/2023 S 32` (`1 → 3` opp, `16` obs, `2019-07–2023-10`, `0.291″` RMS), `S/2023 S 34` (`1 → 3` opp, `16` obs, `2019-07–2023-10`, `0.198″` RMS), `S/2023 S 45` (`1 → 3` opp, `16` obs, `2020-07–2023-10`, `0.265″` RMS), and `S/2023 S 46` (`1 → 2` opp, `16` obs, `2020-06–2023-10`, `0.246″` RMS). Astrometry in [`data/astrometry/saturn_published_extensions.mpc`](../data/astrometry/saturn_published_extensions.mpc); 1,000-yr N-body mean elements stored under `saturn_refits` in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json).
- **Extended published Uranus moons (`1`):** James Mifflin's September 2008 Subaru Suprime-Cam precovery for `S/2023 U 1` (`3 → 5` oppositions, `20` obs, `2008-09–2025-10`, `0.336″` RMS; includes 4 December 2024 MPC Subaru observations). Astrometry in [`data/astrometry/uranus_published_extensions.mpc`](../data/astrometry/uranus_published_extensions.mpc); 100,000-yr N-body mean elements stored under `uranus_refits` in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json).

## Planet & Family Summary

| Planet | Family | Count | `a` range (Gm) | `e` range | `i_ecl` range (°) | `H_V` range | `D` range (km) |
|---|---|---:|---|---|---|---|---|
| Saturn | Inuit | 39 | 11.205–18.391 | 0.084–0.386 | 43.80–50.80 | 11.10–17.10 | 2.53–40.00 |
| Saturn | ↳ Kiviuq | 23 | 11.205–11.953 | 0.255–0.386 | 45.40–50.80 | 12.80–17.10 | 2.53–18.30 |
| Saturn | ↳ Paaliaq | 1 | 14.998–14.998 | 0.378–0.378 | 48.50–48.50 | 12.40–12.40 | 22.00–22.00 |
| Saturn | ↳ Siarnaq | 15 | 17.497–18.391 | 0.084–0.308 | 43.80–48.70 | 11.10–17.00 | 2.65–40.00 |
| Saturn | Norse | 216 | 11.656–27.259 | 0.026–0.909 | 136.50–177.70 | 6.89–17.20 | 2.41–213.00 |
| Saturn | ↳ Kari | 16 | 14.026–25.212 | 0.105–0.665 | 151.80–156.20 | 14.52–17.03 | 2.61–8.29 |
| Saturn | ↳ Mundilfari | 152 | 11.656–27.259 | 0.026–0.610 | 157.10–172.00 | 14.75–17.20 | 2.41–7.46 |
| Saturn | ↳ Narvi | 9 | 17.261–25.024 | 0.124–0.564 | 136.50–146.20 | 14.51–16.90 | 2.77–8.33 |
| Saturn | ↳ Phoebe | 32 | 12.929–26.797 | 0.098–0.517 | 172.10–177.70 | 6.89–16.90 | 2.77–213.00 |
| Saturn | ↳ Skathi | 7 | 12.823–19.997 | 0.104–0.909 | 148.90–151.60 | 14.28–17.00 | 2.65–9.26 |
| Saturn | Gallic | 20 | 16.329–19.570 | 0.441–0.565 | 34.60–40.10 | 11.59–17.10 | 2.53–32.00 |
| Saturn | Other Prograde | 1 | 23.338–23.338 | 0.071–0.071 | 37.40–37.40 | 15.95–15.95 | 4.29–4.29 |
| Uranus | Other Retrograde | 8 | 4.276–20.421 | 0.144–0.579 | 146.80–169.20 | 8.23–14.81 | 7.25–150.00 |
| Uranus | Caliban | 5 | 7.167–7.978 | 0.200–0.251 | 141.40–143.94 | 9.83–14.71 | 7.59–72.00 |
| Uranus | Margaret | 1 | 14.425–14.425 | 0.642–0.642 | 60.50–60.50 | 12.61–12.61 | 20.00–20.00 |
| Neptune | Nereid | 1 | 5.514–5.514 | 0.751–0.751 | 5.10–5.10 | 4.00–4.00 | 340.00–340.00 |
| Neptune | Halimede | 1 | 16.590–16.590 | 0.521–0.521 | 119.60–119.60 | 10.19–10.19 | 61.00–61.00 |
| Neptune | Sao | 3 | 22.240–23.500 | 0.296–0.433 | 36.90–50.20 | 11.10–12.30 | 23.00–40.00 |
| Neptune | Neso | 3 | 47.647–50.700 | 0.413–0.503 | 127.80–135.20 | 10.22–13.38 | 14.00–60.00 |

## External Public Candidates (`12`)

| Planet | Name | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | `R` (km) | Opp | Obs | Arc (d) | RMS | Links |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Saturn | `w525905` | Norse | 16.427 | 0.3226 | 160.86 | 161.10 | 786.1 | 16.64 | 3.12 | 1.56 | 4 | 13 | 6025 | 0.223″ | [Skydex (A. Sibilev)](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch S-D9FEAB](https://sso.fullnode.pro/n-sats/s-d9feab/) |
| Saturn | `Sk335617` | Gallic | 16.695 | 0.4547 | 36.49 | 36.48 | 805.4 | 16.85 | 2.83 | 1.42 | 4 | 16 | 1567.8 | 0.257″ | [MoonSearch S-6F39B6](https://sso.fullnode.pro/n-sats/s-6f39b6/) |
| Saturn | `S5606a` | Gallic | 17.276 | 0.4810 | 37.24 | 37.27 | 847.8 | 16.35 | 3.57 | 1.79 | 4 | 23 | 6436 | 0.316″ | [Skydex (A. Sibilev)](https://skydex.org/jupiter-saturn-itf-2003-2026) · [MoonSearch S-1567BD](https://sso.fullnode.pro/n-sats/s-1567bd/) |
| Saturn | `S8632a` | Norse | 17.297 | 0.1039 | 150.33 | 150.51 | 849.3 | 16.06 | 4.08 | 2.04 | 4 | 24 | 6854 | 0.390″ | [MPML #42410 (J. Mifflin)](https://groups.io/g/mpml/message/42410) · [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-2004-2023) |
| Saturn | `k065418` | Norse | 17.514 | 0.1666 | 169.13 | 169.10 | 865.4 | 16.84 | 2.85 | 1.43 | 3 | 14 | 1568.8 | 0.287″ | [MoonSearch S-5C5D4E](https://sso.fullnode.pro/n-sats/s-5c5d4e/) |
| Saturn | `Sr385319` | Norse | 17.804 | 0.0915 | 162.80 | 162.80 | 887.0 | 16.91 | 2.75 | 1.38 | 6 | 17 | 6854.0 | 0.188″ | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-2019-2023) |
| Saturn | `Sa325214` | Norse | 20.098 | 0.2622 | 166.87 | 167.05 | 1063.8 | 16.66 | 3.09 | 1.55 | 7 | 14 | 6859.8 | 0.195″ | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-b-2005-2023) |
| Saturn | `Sn015721` | Norse | 21.760 | 0.5255 | 168.75 | 168.98 | 1198.5 | 16.59 | 3.20 | 1.60 | 5 | 9 | 6850.9 | 0.159″ | [Skydex (P. Friend)](https://skydex.org/saturn-irregular-moon-candidate-c-2004-2023) |
| Uranus | `u24108b` | Caliban | 7.841 | 0.2091 | 143.67 | 143.67 | 663.4 | 14.71 | 7.59 | 3.80 | 2 | 10 | 5937 | 0.092″ | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24112b` | Caliban | 7.978 | 0.2230 | 143.47 | 143.47 | 680.8 | 14.51 | 8.33 | 4.17 | 4 | 14 | 7384 | 0.137″ | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24112c` | Other Retrograde | 9.938 | 0.3867 | 162.96 | 162.97 | 946.5 | 14.81 | 7.25 | 3.63 | 4 | 13 | 7384 | 0.165″ | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |
| Uranus | `u24116a` | Other Retrograde | 17.695 | 0.4408 | 164.38 | 164.39 | 2248.8 | 14.51 | 8.33 | 4.17 | 5 | 18 | 7417 | 0.140″ | [Skydex (J. Mifflin)](https://skydex.org/uranus-subaru-2008-2024) · [Google Drive (J. Mifflin)](https://drive.google.com/drive/folders/1G0wQyKOFtFMWOe5Kj7tA8GJWOmWR3UX8) |

## Saturn (`276`)

| Name | Source | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | `R` (km) | Ephemeris / Epoch |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `S/2023 S 1` | published | Inuit (Kiviuq) | 11.205 | 0.3860 | 48.80 | 48.75 | 442.9 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2019 S 1` | published | Inuit (Kiviuq) | 11.245 | 0.3830 | 49.50 | 49.45 | 445.2 | 15.62 | 4.99 | 2.50 | SAT457 |
| `S/2004 S 54` | published | Inuit (Kiviuq) | 11.277 | 0.3730 | 48.10 | 48.05 | 447.1 | 16.15 | 3.91 | 1.96 | SAT455 |
| `S/2023 S 56` | published | Inuit (Kiviuq) | 11.287 | 0.3580 | 45.40 | 45.35 | 447.7 | 17.10 | 2.53 | 1.26 | SAT459 |
| `S/2004 S 55` | published | Inuit (Kiviuq) | 11.295 | 0.2600 | 48.90 | 48.85 | 448.2 | 16.47 | 3.38 | 1.69 | SAT455 |
| `S/2020 S 11` | published | Inuit (Kiviuq) | 11.296 | 0.3720 | 48.20 | 48.15 | 448.2 | 16.94 | 2.72 | 1.36 | SAT455 |
| `S/2023 S 7` | published | Inuit (Kiviuq) | 11.303 | 0.3305 | 47.27 | 47.59 | 448.6 | 15.90 | 4.39 | 2.20 | 1,000-yr N-body refit |
| `S/2019 S 22` | published | Inuit (Kiviuq) | 11.305 | 0.3690 | 47.30 | 47.25 | 448.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 49` | published | Inuit (Kiviuq) | 11.306 | 0.3730 | 48.00 | 47.95 | 448.8 | 16.95 | 2.71 | 1.35 | SAT459 |
| `Kiviuq` | published | Inuit (Kiviuq) | 11.307 | 0.2750 | 48.00 | 47.95 | 448.9 | 12.80 | 18.30 | 9.15 | SAT456 |
| `S/2023 S 2` | published | Inuit (Kiviuq) | 11.310 | 0.3390 | 45.70 | 45.65 | 449.1 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2019 S 23` | published | Inuit (Kiviuq) | 11.310 | 0.2550 | 48.70 | 48.65 | 449.1 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 12` | published | Inuit (Kiviuq) | 11.315 | 0.2600 | 50.80 | 50.76 | 449.3 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2005 S 4` | published | Inuit (Kiviuq) | 11.325 | 0.3150 | 48.00 | 47.95 | 449.9 | 15.73 | 4.75 | 2.37 | SAT457 |
| `S/2019 S 25` | published | Inuit (Kiviuq) | 11.329 | 0.2710 | 48.10 | 48.05 | 450.2 | 16.38 | 3.52 | 1.76 | SAT455 |
| `S/2020 S 1` | published | Inuit (Kiviuq) | 11.339 | 0.3370 | 48.20 | 48.15 | 450.8 | 15.93 | 4.33 | 2.17 | SAT457 |
| `Ijiraq` | published | Inuit (Kiviuq) | 11.345 | 0.2930 | 49.20 | 49.15 | 451.1 | 13.22 | 15.08 | 7.54 | SAT456 |
| `S/2020 S 48` | published | Inuit (Kiviuq) | 11.355 | 0.3730 | 45.90 | 45.85 | 451.8 | 16.80 | 2.90 | 1.45 | SAT459 |
| `S/2019 S 24` | published | Inuit (Kiviuq) | 11.361 | 0.3450 | 46.70 | 46.65 | 452.1 | 16.10 | 4.00 | 2.00 | SAT455 |
| `S/2007 S 10` | published | Inuit (Kiviuq) | 11.365 | 0.3670 | 45.80 | 45.75 | 452.4 | 16.13 | 3.95 | 1.97 | SAT455 |
| `S/2019 S 26` | published | Inuit (Kiviuq) | 11.391 | 0.3650 | 48.10 | 48.05 | 453.9 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2020 S 13` | published | Inuit (Kiviuq) | 11.416 | 0.3730 | 48.00 | 47.95 | 455.4 | 16.49 | 3.35 | 1.67 | SAT455 |
| `S/2023 S 50` | published | Norse (Mundilfari) | 11.656 | 0.2630 | 166.10 | 166.32 | 469.8 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2023 S 6` | published | Inuit (Kiviuq) | 11.953 | 0.3360 | 47.40 | 47.35 | 487.9 | 16.40 | 3.49 | 1.74 | SAT455 |
| `S/2023 S 38` | published | Norse (Skathi) | 12.823 | 0.9090 | 149.20 | 149.29 | 546.3 | 17.00 | 2.65 | 1.32 | SAT455 |
| `Phoebe` | published | Norse (Phoebe) | 12.929 | 0.1640 | 175.20 | 175.20 | 550.3 | 6.89 | 213.00 | 106.50 | SAT441 |
| `S/2023 S 9` | published | Norse (Phoebe) | 13.168 | 0.1410 | 172.20 | 172.61 | 564.1 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2006 S 20` | published | Norse (Phoebe) | 13.194 | 0.2060 | 173.10 | 173.56 | 565.8 | 15.67 | 4.88 | 2.44 | SAT457 |
| `S/2004 S 56` | published | Norse (Mundilfari) | 13.670 | 0.3390 | 161.60 | 161.76 | 596.7 | 15.83 | 4.53 | 2.27 | SAT455 |
| `S/2023 S 8` | published | Norse (Mundilfari) | 14.019 | 0.1220 | 166.90 | 167.13 | 619.7 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 62` | published | Norse (Kari) | 14.026 | 0.4670 | 155.60 | 155.72 | 620.1 | 17.03 | 2.61 | 1.30 | SAT459 |
| `S/2023 S 11` | published | Norse (Mundilfari) | 14.046 | 0.3000 | 170.90 | 171.24 | 621.5 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2006 S 9` | published | Norse (Phoebe) | 14.407 | 0.2490 | 173.00 | 173.46 | 645.6 | 16.36 | 3.55 | 1.78 | SAT457 |
| `S/2006 S 21` | published | Norse (Mundilfari) | 14.976 | 0.2040 | 169.80 | 170.11 | 684.3 | 16.71 | 3.02 | 1.51 | SAT455 |
| `Paaliaq` | published | Inuit (Paaliaq) | 14.998 | 0.3780 | 48.50 | 48.45 | 685.7 | 12.40 | 22.00 | 11.00 | SAT456 |
| `S/2006 S 22` | published | Norse (Mundilfari) | 15.110 | 0.2460 | 172.00 | 172.39 | 693.4 | 16.66 | 3.09 | 1.55 | SAT455 |
| `S/2023 S 13` | published | Norse (Mundilfari) | 15.193 | 0.1790 | 168.50 | 168.77 | 699.2 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2023 S 10` | published | Norse (Mundilfari) | 15.500 | 0.3020 | 163.00 | 163.18 | 720.5 | 16.70 | 3.04 | 1.52 | SAT455 |
| `Skathi` | published | Norse (Skathi) | 15.575 | 0.2810 | 151.60 | 151.70 | 725.7 | 14.52 | 8.29 | 4.14 | SAT456 |
| `S/2023 S 12` | published | Norse (Mundilfari) | 15.806 | 0.6010 | 168.80 | 169.08 | 741.9 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2007 S 5` | published | Norse (Mundilfari) | 15.836 | 0.1040 | 158.40 | 158.54 | 744.0 | 16.39 | 3.50 | 1.75 | SAT457 |
| `S/2007 S 7` | published | Norse (Mundilfari) | 15.932 | 0.2170 | 169.30 | 169.59 | 750.8 | 16.22 | 3.79 | 1.89 | SAT457 |
| `S/2007 S 2` | published | Norse (Phoebe) | 15.939 | 0.2320 | 174.00 | 174.54 | 751.3 | 15.50 | 5.28 | 2.64 | SAT457 |
| `S/2004 S 37` | published | Norse (Mundilfari) | 15.956 | 0.4480 | 158.20 | 158.34 | 752.5 | 15.91 | 4.37 | 2.19 | SAT457 |
| `S/2004 S 47` | published | Norse (Mundilfari) | 16.051 | 0.2910 | 160.90 | 161.06 | 759.2 | 16.29 | 3.67 | 1.83 | SAT457 |
| `S/2004 S 40` | published | Norse (Mundilfari) | 16.076 | 0.2970 | 169.20 | 169.49 | 761.0 | 16.29 | 3.67 | 1.83 | SAT457 |
| `S/2020 S 14` | published | Norse (Mundilfari) | 16.186 | 0.3130 | 161.70 | 161.86 | 768.9 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2019 S 27` | published | Norse (Mundilfari) | 16.267 | 0.4200 | 162.10 | 162.27 | 774.6 | 16.60 | 3.18 | 1.59 | SAT455 |
| `Albiorix` | published | Gallic | 16.329 | 0.4820 | 36.80 | 36.73 | 779.1 | 11.59 | 32.00 | 16.00 | SAT456 |
| `w525905` | extra public | Norse (Mundilfari) | 16.427 | 0.3226 | 160.86 | 161.10 | 786.1 | 16.64 | 3.12 | 1.56 | 1,000-yr N-body |
| `S/2019 S 2` | published | Norse (Phoebe) | 16.560 | 0.2790 | 173.30 | 173.78 | 795.7 | 16.44 | 3.42 | 1.71 | SAT457 |
| `Sk335617` | extra public | Gallic | 16.695 | 0.4547 | 36.49 | 36.48 | 805.4 | 16.85 | 2.83 | 1.42 | 1,000-yr N-body |
| `S/2020 S 15` | published | Gallic | 16.729 | 0.4620 | 37.10 | 37.03 | 807.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 14` | published | Norse (Mundilfari) | 16.853 | 0.4970 | 171.60 | 171.97 | 816.9 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2023 S 55` | published | Gallic | 16.875 | 0.4910 | 35.90 | 35.83 | 818.5 | 16.90 | 2.77 | 1.39 | SAT459 |
| `S/2020 S 16` | published | Norse (Mundilfari) | 16.963 | 0.4050 | 167.30 | 167.54 | 824.9 | 16.50 | 3.33 | 1.67 | SAT455 |
| `Bebhionn` | published | Gallic | 17.027 | 0.4590 | 38.60 | 38.53 | 829.6 | 15.03 | 6.55 | 3.28 | SAT456 |
| `S/2007 S 8` | published | Gallic | 17.049 | 0.4900 | 36.20 | 36.13 | 831.2 | 15.97 | 4.25 | 2.13 | SAT457 |
| `S/2004 S 29` | published | Gallic | 17.064 | 0.4850 | 38.60 | 38.53 | 832.3 | 15.76 | 4.68 | 2.34 | SAT456 |
| `S/2019 S 3` | published | Norse (Mundilfari) | 17.077 | 0.2480 | 166.90 | 167.13 | 833.2 | 16.27 | 3.70 | 1.85 | SAT457 |
| `S/2020 S 17` | published | Norse (Skathi) | 17.094 | 0.3780 | 148.90 | 148.99 | 834.4 | 16.35 | 3.57 | 1.78 | SAT455 |
| `S/2023 S 53` | published | Norse (Mundilfari) | 17.181 | 0.1030 | 171.20 | 171.56 | 840.8 | 16.80 | 2.90 | 1.45 | SAT459 |
| `S/2023 S 58` | published | Norse (Mundilfari) | 17.206 | 0.0930 | 169.60 | 169.90 | 842.7 | 16.87 | 2.81 | 1.40 | SAT459 |
| `S/2023 S 20` | published | Norse (Narvi) | 17.261 | 0.4420 | 136.50 | 136.56 | 846.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 18` | published | Gallic | 17.269 | 0.4542 | 37.60 | 37.60 | 847.3 | 16.80 | 2.90 | 1.45 | 1,000-yr N-body refit |
| `S5606a` | extra public | Gallic | 17.276 | 0.4810 | 37.24 | 37.27 | 847.8 | 16.35 | 3.57 | 1.79 | 1,000-yr N-body |
| `S8632a` | extra public | Norse (Skathi) | 17.297 | 0.1039 | 150.33 | 150.51 | 849.3 | 16.06 | 4.08 | 2.04 | 1,000-yr N-body |
| `S/2019 S 29` | published | Gallic | 17.354 | 0.4410 | 37.70 | 37.63 | 853.6 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2023 S 17` | published | Gallic | 17.385 | 0.4980 | 35.90 | 35.83 | 855.9 | 17.10 | 2.53 | 1.26 | SAT455 |
| `S/2020 S 7` | published | Norse (Mundilfari) | 17.394 | 0.5000 | 161.40 | 161.56 | 856.5 | 16.80 | 2.90 | 1.45 | SAT457 |
| `S/2007 S 11` | published | Gallic | 17.434 | 0.4990 | 35.50 | 35.42 | 859.5 | 16.30 | 3.65 | 1.83 | SAT455 |
| `S/2023 S 54` | published | Gallic | 17.485 | 0.4800 | 37.80 | 37.73 | 863.3 | 17.00 | 2.65 | 1.32 | SAT459 |
| `S/2023 S 60` | published | Norse (Mundilfari) | 17.494 | 0.2060 | 170.70 | 171.04 | 864.0 | 16.82 | 2.87 | 1.44 | SAT459 |
| `S/2019 S 28` | published | Norse (Mundilfari) | 17.496 | 0.1990 | 158.40 | 158.54 | 864.1 | 16.29 | 3.67 | 1.83 | SAT455 |
| `S/2004 S 31` | published | Inuit (Siarnaq) | 17.497 | 0.1590 | 48.00 | 47.95 | 863.9 | 15.61 | 5.02 | 2.51 | SAT457 |
| `Erriapus` | published | Gallic | 17.507 | 0.4750 | 37.10 | 37.03 | 864.9 | 13.77 | 11.71 | 5.85 | SAT456 |
| `k065418` | extra public | Norse (Mundilfari) | 17.514 | 0.1666 | 169.13 | 169.10 | 865.4 | 16.84 | 2.85 | 1.43 | 1,000-yr N-body |
| `S/2023 S 19` | published | Inuit (Siarnaq) | 17.590 | 0.0920 | 48.20 | 48.15 | 870.9 | 17.00 | 2.65 | 1.32 | SAT455 |
| `Skoll` | published | Norse (Mundilfari) | 17.623 | 0.4630 | 159.40 | 159.54 | 873.6 | 15.37 | 5.60 | 2.80 | SAT456 |
| `S/2023 S 3` | published | Inuit (Siarnaq) | 17.646 | 0.1780 | 46.90 | 46.85 | 875.0 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2023 S 16` | published | Norse (Mundilfari) | 17.648 | 0.2618 | 162.88 | 163.18 | 875.3 | 16.80 | 2.90 | 1.45 | 1,000-yr N-body refit |
| `S/2019 S 30` | published | Norse (Mundilfari) | 17.710 | 0.1070 | 168.30 | 168.56 | 880.0 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2023 S 22` | published | Inuit (Siarnaq) | 17.711 | 0.2013 | 46.73 | 47.05 | 880.0 | 16.20 | 3.82 | 1.91 | 1,000-yr N-body refit |
| `S/2020 S 19` | published | Inuit (Siarnaq) | 17.727 | 0.1590 | 48.10 | 48.05 | 881.0 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2019 S 31` | published | Gallic | 17.739 | 0.4880 | 39.80 | 39.74 | 882.2 | 16.50 | 3.33 | 1.67 | SAT455 |
| `Tarqeq` | published | Inuit (Siarnaq) | 17.751 | 0.1440 | 48.70 | 48.65 | 882.9 | 14.76 | 7.42 | 3.71 | SAT456 |
| `S/2023 S 21` | published | Norse (Mundilfari) | 17.755 | 0.0770 | 157.30 | 157.43 | 883.3 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2023 S 4` | published | Norse (Mundilfari) | 17.765 | 0.2760 | 170.00 | 170.31 | 884.1 | 16.40 | 3.49 | 1.74 | SAT455 |
| `S/2020 S 18` | published | Norse (Mundilfari) | 17.778 | 0.1800 | 168.90 | 169.18 | 885.1 | 16.62 | 3.15 | 1.58 | SAT455 |
| `Sr385319` | extra public | Norse (Mundilfari) | 17.804 | 0.0915 | 162.80 | 162.80 | 887.0 | 16.91 | 2.75 | 1.38 | 1,000-yr N-body |
| `S/2019 S 14` | published | Inuit (Siarnaq) | 17.853 | 0.1720 | 46.20 | 46.15 | 890.6 | 16.20 | 3.82 | 1.91 | SAT457 |
| `S/2020 S 2` | published | Norse (Mundilfari) | 17.869 | 0.1520 | 170.70 | 171.04 | 891.9 | 16.81 | 2.89 | 1.44 | SAT457 |
| `Siarnaq` | published | Inuit (Siarnaq) | 17.881 | 0.3080 | 47.80 | 47.75 | 892.7 | 11.10 | 40.00 | 20.00 | SAT456 |
| `S/2019 S 4` | published | Norse (Mundilfari) | 17.952 | 0.4080 | 170.10 | 170.41 | 898.1 | 16.60 | 3.18 | 1.59 | SAT457 |
| `S/2019 S 32` | published | Inuit (Siarnaq) | 17.970 | 0.2740 | 46.78 | 46.66 | 899.4 | 15.70 | 4.81 | 2.41 | 1,000-yr N-body refit |
| `S/2020 S 20` | published | Norse (Mundilfari) | 17.997 | 0.1330 | 169.80 | 170.11 | 901.5 | 16.66 | 3.09 | 1.55 | SAT455 |
| `S/2020 S 3` | published | Inuit (Siarnaq) | 18.057 | 0.1420 | 46.00 | 45.95 | 905.8 | 16.38 | 3.52 | 1.76 | SAT457 |
| `S/2023 S 61` | published | Norse (Mundilfari) | 18.068 | 0.5570 | 158.00 | 158.13 | 906.8 | 16.59 | 3.20 | 1.60 | SAT459 |
| `S/2004 S 41` | published | Norse (Mundilfari) | 18.095 | 0.3010 | 165.70 | 165.91 | 908.9 | 16.26 | 3.72 | 1.86 | SAT457 |
| `S/2005 S 6` | published | Inuit (Siarnaq) | 18.107 | 0.0840 | 47.70 | 47.65 | 909.6 | 16.31 | 3.63 | 1.82 | SAT455 |
| `S/2004 S 57` | published | Norse (Mundilfari) | 18.151 | 0.2630 | 167.90 | 168.16 | 913.1 | 16.20 | 3.82 | 1.91 | SAT455 |
| `S/2019 S 6` | published | Inuit (Siarnaq) | 18.206 | 0.1200 | 46.40 | 46.35 | 917.1 | 15.82 | 4.56 | 2.28 | SAT457 |
| `S/2006 S 24` | published | Norse (Mundilfari) | 18.211 | 0.3520 | 165.90 | 166.12 | 917.6 | 16.84 | 2.85 | 1.42 | SAT455 |
| `Tarvos` | published | Gallic | 18.217 | 0.5220 | 37.80 | 37.73 | 918.0 | 13.24 | 14.94 | 7.47 | SAT456 |
| `S/2020 S 4` | published | Gallic | 18.236 | 0.4960 | 40.10 | 40.04 | 919.5 | 16.94 | 2.72 | 1.36 | SAT457 |
| `S/2023 S 30` | published | Norse (Narvi) | 18.238 | 0.4930 | 142.40 | 142.47 | 919.7 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2004 S 42` | published | Norse (Mundilfari) | 18.241 | 0.1580 | 165.70 | 165.91 | 919.9 | 16.15 | 3.91 | 1.96 | SAT457 |
| `S/2023 S 15` | published | Norse (Mundilfari) | 18.241 | 0.5490 | 161.90 | 162.07 | 919.9 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2004 S 58` | published | Inuit (Siarnaq) | 18.255 | 0.2490 | 45.70 | 45.65 | 920.8 | 15.81 | 4.58 | 2.29 | SAT455 |
| `S/2006 S 23` | published | Inuit (Siarnaq) | 18.270 | 0.1900 | 43.80 | 43.74 | 921.9 | 16.39 | 3.50 | 1.75 | SAT455 |
| `Hyrrokkin` | published | Norse (Skathi) | 18.341 | 0.3360 | 149.90 | 149.99 | 927.5 | 14.28 | 9.26 | 4.63 | SAT456 |
| `S/2023 S 24` | published | Norse (Mundilfari) | 18.352 | 0.3740 | 169.70 | 170.00 | 928.2 | 16.70 | 3.04 | 1.52 | SAT455 |
| `Greip` | published | Norse (Phoebe) | 18.380 | 0.3170 | 174.20 | 174.76 | 930.4 | 15.32 | 5.73 | 2.87 | SAT456 |
| `S/2020 S 5` | published | Inuit (Siarnaq) | 18.391 | 0.2200 | 48.20 | 48.15 | 931.2 | 16.63 | 3.14 | 1.57 | SAT457 |
| `S/2019 S 34` | published | Gallic | 18.447 | 0.5360 | 37.60 | 37.53 | 935.4 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2004 S 13` | published | Norse (Mundilfari) | 18.454 | 0.2650 | 169.00 | 169.28 | 936.1 | 16.35 | 3.57 | 1.78 | SAT457 |
| `S/2023 S 63` | published | Norse (Mundilfari) | 18.483 | 0.2660 | 165.00 | 165.20 | 938.3 | 16.06 | 4.08 | 2.04 | SAT459 |
| `S/2005 S 7` | published | Gallic | 18.503 | 0.5650 | 34.60 | 34.52 | 939.7 | 16.43 | 3.44 | 1.72 | SAT455 |
| `S/2007 S 6` | published | Norse (Mundilfari) | 18.545 | 0.1680 | 166.50 | 166.73 | 943.0 | 16.28 | 3.69 | 1.84 | SAT457 |
| `S/2019 S 35` | published | Norse (Mundilfari) | 18.558 | 0.5770 | 157.30 | 157.43 | 944.0 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2006 S 25` | published | Norse (Mundilfari) | 18.572 | 0.3030 | 158.80 | 158.94 | 945.1 | 16.39 | 3.50 | 1.75 | SAT455 |
| `Mundilfari` | published | Norse (Mundilfari) | 18.588 | 0.2110 | 167.10 | 167.34 | 946.3 | 14.75 | 7.46 | 3.73 | SAT456 |
| `S/2006 S 26` | published | Norse (Mundilfari) | 18.619 | 0.2480 | 171.90 | 172.29 | 948.7 | 16.53 | 3.28 | 1.64 | SAT455 |
| `S/2019 S 33` | published | Norse (Mundilfari) | 18.696 | 0.2890 | 170.40 | 170.73 | 954.5 | 16.30 | 3.65 | 1.83 | SAT455 |
| `S/2006 S 1` | published | Norse (Kari) | 18.746 | 0.1050 | 156.10 | 156.22 | 958.3 | 15.62 | 4.99 | 2.50 | SAT457 |
| `S/2020 S 21` | published | Norse (Mundilfari) | 18.862 | 0.3070 | 169.90 | 170.21 | 967.3 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 46` | published | Norse (Mundilfari) | 18.892 | 0.2070 | 167.30 | 167.54 | 969.6 | 16.80 | 2.90 | 1.45 | SAT459 |
| `S/2004 S 43` | published | Norse (Mundilfari) | 18.936 | 0.4320 | 171.10 | 171.45 | 972.9 | 16.37 | 3.54 | 1.77 | SAT457 |
| `S/2023 S 23` | published | Norse (Mundilfari) | 18.959 | 0.3550 | 164.84 | 165.10 | 974.7 | 16.40 | 3.49 | 1.74 | 1,000-yr N-body refit |
| `S/2006 S 10` | published | Norse (Mundilfari) | 18.980 | 0.1510 | 161.60 | 161.76 | 976.3 | 16.45 | 3.41 | 1.70 | SAT457 |
| `S/2019 S 5` | published | Norse (Mundilfari) | 19.090 | 0.2160 | 158.80 | 158.94 | 984.9 | 16.59 | 3.20 | 1.60 | SAT457 |
| `S/2023 S 25` | published | Norse (Mundilfari) | 19.137 | 0.2810 | 166.40 | 166.63 | 988.5 | 17.00 | 2.65 | 1.32 | SAT455 |
| `S/2004 S 59` | published | Norse (Mundilfari) | 19.171 | 0.2620 | 167.30 | 167.54 | 991.2 | 16.37 | 3.54 | 1.77 | SAT455 |
| `S/2006 S 27` | published | Norse (Mundilfari) | 19.206 | 0.1400 | 170.50 | 170.83 | 993.8 | 16.30 | 3.65 | 1.83 | SAT455 |
| `Gridr` | published | Norse (Mundilfari) | 19.251 | 0.1870 | 163.90 | 164.09 | 997.3 | 15.79 | 4.62 | 2.31 | SAT456 |
| `Bergelmir` | published | Norse (Mundilfari) | 19.268 | 0.1450 | 158.80 | 158.94 | 998.6 | 15.17 | 6.14 | 3.07 | SAT456 |
| `Jarnsaxa` | published | Norse (Mundilfari) | 19.273 | 0.2180 | 163.00 | 163.18 | 999.1 | 15.62 | 4.99 | 2.50 | SAT456 |
| `Narvi` | published | Norse (Narvi) | 19.285 | 0.4410 | 142.20 | 142.27 | 999.9 | 14.51 | 8.33 | 4.16 | SAT456 |
| `S/2023 S 44` | published | Norse (Mundilfari) | 19.292 | 0.4340 | 167.40 | 167.64 | 1000.5 | 16.60 | 3.18 | 1.59 | SAT455 |
| `Suttungr` | published | Norse (Phoebe) | 19.392 | 0.1160 | 175.70 | 176.49 | 1008.2 | 14.65 | 7.81 | 3.90 | SAT456 |
| `S/2020 S 22` | published | Norse (Mundilfari) | 19.443 | 0.0590 | 161.30 | 161.46 | 1012.2 | 16.66 | 3.09 | 1.55 | SAT455 |
| `S/2004 S 44` | published | Norse (Mundilfari) | 19.515 | 0.1290 | 167.70 | 167.95 | 1017.9 | 15.91 | 4.37 | 2.19 | SAT457 |
| `S/2004 S 60` | published | Norse (Phoebe) | 19.517 | 0.2800 | 173.80 | 174.32 | 1018.1 | 16.58 | 3.21 | 1.60 | SAT455 |
| `S/2006 S 12` | published | Gallic | 19.570 | 0.5420 | 38.60 | 38.53 | 1022.3 | 16.12 | 3.97 | 1.98 | SAT457 |
| `S/2007 S 3` | published | Norse (Phoebe) | 19.614 | 0.1500 | 173.80 | 174.32 | 1025.7 | 15.68 | 4.86 | 2.43 | SAT457 |
| `S/2004 S 45` | published | Norse (Kari) | 19.694 | 0.5510 | 154.00 | 154.11 | 1031.9 | 15.89 | 4.41 | 2.21 | SAT457 |
| `Hati` | published | Norse (Mundilfari) | 19.695 | 0.3720 | 165.40 | 165.61 | 1032.0 | 15.46 | 5.38 | 2.69 | SAT456 |
| `S/2004 S 17` | published | Norse (Mundilfari) | 19.699 | 0.1620 | 167.90 | 168.16 | 1032.4 | 15.83 | 4.53 | 2.27 | SAT457 |
| `S/2006 S 11` | published | Norse (Phoebe) | 19.712 | 0.1430 | 174.10 | 174.65 | 1033.4 | 16.47 | 3.38 | 1.69 | SAT457 |
| `S/2004 S 12` | published | Norse (Mundilfari) | 19.801 | 0.3370 | 164.70 | 164.90 | 1040.4 | 15.85 | 4.49 | 2.25 | SAT457 |
| `S/2020 S 23` | published | Norse (Mundilfari) | 19.802 | 0.0890 | 165.00 | 165.20 | 1040.4 | 16.71 | 3.02 | 1.51 | SAT455 |
| `S/2023 S 27` | published | Norse (Skathi) | 19.820 | 0.6520 | 151.10 | 151.20 | 1041.9 | 16.50 | 3.33 | 1.67 | SAT455 |
| `Eggther` | published | Norse (Mundilfari) | 19.845 | 0.1570 | 165.00 | 165.20 | 1043.8 | 15.41 | 5.50 | 2.75 | SAT456 |
| `S/2023 S 28` | published | Norse (Mundilfari) | 19.881 | 0.5750 | 168.70 | 168.97 | 1046.6 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2023 S 37` | published | Norse (Phoebe) | 19.890 | 0.2150 | 172.30 | 172.71 | 1047.4 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2023 S 26` | published | Norse (Mundilfari) | 19.894 | 0.3060 | 163.90 | 164.09 | 1047.8 | 16.90 | 2.77 | 1.39 | SAT455 |
| `S/2019 S 36` | published | Norse (Mundilfari) | 19.903 | 0.1610 | 166.90 | 167.13 | 1048.4 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2006 S 13` | published | Norse (Mundilfari) | 19.953 | 0.3130 | 162.00 | 162.17 | 1052.3 | 16.07 | 4.06 | 2.03 | SAT457 |
| `S/2019 S 37` | published | Norse (Skathi) | 19.997 | 0.4040 | 149.90 | 149.99 | 1055.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 29` | published | Norse (Phoebe) | 20.042 | 0.1410 | 172.20 | 172.61 | 1059.4 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 59` | published | Norse (Mundilfari) | 20.064 | 0.4670 | 169.50 | 169.80 | 1061.0 | 16.92 | 2.74 | 1.37 | SAT459 |
| `Sa325214` | extra public | Norse (Mundilfari) | 20.098 | 0.2622 | 166.87 | 167.05 | 1063.8 | 16.66 | 3.09 | 1.55 | 1,000-yr N-body |
| `S/2007 S 9` | published | Norse (Mundilfari) | 20.175 | 0.3600 | 159.30 | 159.44 | 1069.8 | 16.04 | 4.12 | 2.06 | SAT457 |
| `S/2019 S 7` | published | Norse (Phoebe) | 20.185 | 0.2330 | 174.20 | 174.76 | 1070.8 | 16.19 | 3.84 | 1.92 | SAT457 |
| `S/2019 S 8` | published | Norse (Phoebe) | 20.287 | 0.3110 | 172.80 | 173.24 | 1078.9 | 16.31 | 3.63 | 1.82 | SAT457 |
| `Farbauti` | published | Norse (Kari) | 20.291 | 0.2490 | 156.20 | 156.32 | 1079.1 | 15.73 | 4.75 | 2.37 | SAT456 |
| `Thrymr` | published | Norse (Phoebe) | 20.331 | 0.4670 | 175.00 | 175.66 | 1082.2 | 14.31 | 9.13 | 4.57 | SAT456 |
| `Bestla` | published | Norse (Narvi) | 20.338 | 0.4860 | 138.30 | 138.36 | 1082.9 | 14.63 | 7.88 | 3.94 | SAT456 |
| `S/2023 S 48` | published | Norse (Mundilfari) | 20.347 | 0.1032 | 169.57 | 169.46 | 1083.6 | 16.60 | 3.18 | 1.59 | 1,000-yr N-body refit |
| `S/2019 S 9` | published | Norse (Mundilfari) | 20.360 | 0.4330 | 159.50 | 159.65 | 1084.6 | 16.22 | 3.79 | 1.89 | SAT457 |
| `S/2004 S 46` | published | Norse (Phoebe) | 20.514 | 0.2490 | 177.20 | 178.72 | 1097.0 | 16.29 | 3.67 | 1.83 | SAT457 |
| `S/2023 S 57` | published | Norse (Mundilfari) | 20.536 | 0.2450 | 168.00 | 168.26 | 1098.8 | 17.20 | 2.41 | 1.21 | SAT459 |
| `Angrboda` | published | Norse (Phoebe) | 20.591 | 0.2160 | 177.70 | 180.00 | 1103.2 | 16.20 | 3.82 | 1.91 | SAT456 |
| `S/2020 S 24` | published | Norse (Mundilfari) | 20.618 | 0.2300 | 159.60 | 159.75 | 1105.4 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2019 S 11` | published | Norse (Narvi) | 20.664 | 0.5130 | 144.60 | 144.68 | 1109.1 | 16.18 | 3.86 | 1.93 | SAT457 |
| `Aegir` | published | Norse (Mundilfari) | 20.664 | 0.2550 | 166.10 | 166.32 | 1109.1 | 15.53 | 5.21 | 2.60 | SAT456 |
| `S/2019 S 10` | published | Norse (Mundilfari) | 20.700 | 0.2480 | 163.90 | 164.09 | 1112.0 | 16.64 | 3.12 | 1.56 | SAT457 |
| `Beli` | published | Norse (Mundilfari) | 20.704 | 0.0870 | 158.90 | 159.04 | 1112.3 | 16.08 | 4.04 | 2.02 | SAT456 |
| `S/2023 S 31` | published | Norse (Mundilfari) | 20.729 | 0.1820 | 163.00 | 163.18 | 1114.3 | 17.00 | 2.65 | 1.32 | SAT455 |
| `S/2020 S 25` | published | Norse (Mundilfari) | 20.764 | 0.3160 | 171.80 | 172.18 | 1117.1 | 17.00 | 2.65 | 1.32 | SAT455 |
| `S/2023 S 39` | published | Norse (Mundilfari) | 20.825 | 0.1240 | 164.80 | 165.00 | 1122.0 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2019 S 12` | published | Norse (Mundilfari) | 20.895 | 0.4760 | 167.10 | 167.34 | 1127.6 | 16.25 | 3.74 | 1.87 | SAT457 |
| `Gerd` | published | Norse (Phoebe) | 20.948 | 0.5170 | 174.40 | 174.98 | 1131.9 | 15.94 | 4.31 | 2.16 | SAT456 |
| `S/2019 S 13` | published | Norse (Phoebe) | 20.965 | 0.3180 | 177.30 | 178.95 | 1133.3 | 16.62 | 3.15 | 1.58 | SAT457 |
| `S/2004 S 61` | published | Norse (Mundilfari) | 20.987 | 0.4660 | 168.40 | 168.67 | 1135.1 | 16.33 | 3.60 | 1.80 | SAT455 |
| `S/2006 S 14` | published | Norse (Mundilfari) | 21.062 | 0.0600 | 166.70 | 166.93 | 1141.3 | 16.47 | 3.38 | 1.69 | SAT457 |
| `S/2023 S 40` | published | Norse (Mundilfari) | 21.065 | 0.3420 | 169.60 | 169.90 | 1141.5 | 16.90 | 2.77 | 1.39 | SAT455 |
| `Gunnlod` | published | Norse (Mundilfari) | 21.142 | 0.2510 | 160.40 | 160.55 | 1147.7 | 15.72 | 4.77 | 2.38 | SAT456 |
| `S/2019 S 15` | published | Norse (Mundilfari) | 21.191 | 0.2570 | 157.80 | 157.93 | 1151.7 | 16.46 | 3.39 | 1.70 | SAT457 |
| `S/2020 S 6` | published | Norse (Mundilfari) | 21.253 | 0.4800 | 166.90 | 167.13 | 1156.8 | 16.56 | 3.24 | 1.62 | SAT457 |
| `S/2020 S 26` | published | Norse (Mundilfari) | 21.264 | 0.2730 | 163.20 | 163.38 | 1157.8 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2023 S 41` | published | Norse (Phoebe) | 21.286 | 0.2790 | 172.10 | 172.50 | 1159.5 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2004 S 7` | published | Norse (Mundilfari) | 21.328 | 0.5110 | 164.80 | 165.00 | 1162.9 | 15.58 | 5.09 | 2.54 | SAT457 |
| `S/2006 S 3` | published | Norse (Kari) | 21.353 | 0.4320 | 156.10 | 156.22 | 1165.0 | 15.61 | 5.02 | 2.51 | SAT457 |
| `S/2005 S 5` | published | Norse (Mundilfari) | 21.365 | 0.5880 | 169.50 | 169.80 | 1166.0 | 16.34 | 3.59 | 1.79 | SAT457 |
| `S/2020 S 47` | published | Norse (Narvi) | 21.397 | 0.5640 | 146.10 | 146.18 | 1168.6 | 16.70 | 3.04 | 1.52 | SAT459 |
| `Skrymir` | published | Norse (Phoebe) | 21.447 | 0.4370 | 175.60 | 176.37 | 1172.7 | 15.54 | 5.18 | 2.59 | SAT456 |
| `S/2023 S 32` | published | Norse (Mundilfari) | 21.485 | 0.1053 | 169.47 | 169.66 | 1175.8 | 17.20 | 2.41 | 1.21 | 1,000-yr N-body refit |
| `S/2023 S 33` | published | Norse (Kari) | 21.622 | 0.6650 | 155.80 | 155.92 | 1187.1 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2006 S 16` | published | Norse (Mundilfari) | 21.721 | 0.2040 | 164.10 | 164.29 | 1195.1 | 16.54 | 3.27 | 1.63 | SAT457 |
| `Sn015721` | extra public | Norse (Mundilfari) | 21.760 | 0.5255 | 168.75 | 168.98 | 1198.5 | 16.59 | 3.20 | 1.60 | 1,000-yr N-body |
| `S/2023 S 49` | published | Norse (Mundilfari) | 21.767 | 0.0260 | 171.70 | 172.08 | 1199.0 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2023 S 45` | published | Norse (Mundilfari) | 21.788 | 0.6100 | 158.78 | 158.78 | 1200.8 | 16.90 | 2.77 | 1.39 | 1,000-yr N-body refit |
| `S/2020 S 30` | published | Norse (Kari) | 21.791 | 0.6010 | 154.20 | 154.31 | 1201.0 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2006 S 15` | published | Norse (Mundilfari) | 21.800 | 0.1170 | 161.10 | 161.26 | 1201.7 | 16.17 | 3.88 | 1.94 | SAT457 |
| `S/2020 S 27` | published | Norse (Narvi) | 21.802 | 0.2550 | 145.30 | 145.38 | 1202.0 | 16.40 | 3.49 | 1.74 | SAT455 |
| `S/2023 S 42` | published | Norse (Mundilfari) | 21.837 | 0.0590 | 166.70 | 166.93 | 1204.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2004 S 28` | published | Norse (Mundilfari) | 21.866 | 0.1590 | 167.90 | 168.16 | 1207.2 | 15.74 | 4.73 | 2.36 | SAT457 |
| `S/2020 S 32` | published | Norse (Mundilfari) | 21.884 | 0.5020 | 169.10 | 169.38 | 1208.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2006 S 28` | published | Norse (Phoebe) | 21.955 | 0.2100 | 172.90 | 173.35 | 1214.5 | 16.27 | 3.70 | 1.85 | SAT455 |
| `S/2020 S 8` | published | Norse (Mundilfari) | 21.967 | 0.2520 | 161.80 | 161.97 | 1215.6 | 16.40 | 3.49 | 1.74 | SAT457 |
| `S/2020 S 28` | published | Norse (Mundilfari) | 21.994 | 0.4740 | 160.10 | 160.25 | 1217.8 | 16.70 | 3.04 | 1.52 | SAT455 |
| `Alvaldi` | published | Norse (Phoebe) | 21.994 | 0.2380 | 177.40 | 179.25 | 1217.8 | 15.65 | 4.93 | 2.46 | SAT456 |
| `S/2019 S 38` | published | Norse (Mundilfari) | 21.998 | 0.3990 | 163.00 | 163.18 | 1218.3 | 16.70 | 3.04 | 1.52 | SAT455 |
| `Kari` | published | Norse (Kari) | 22.032 | 0.4690 | 153.00 | 153.11 | 1221.0 | 14.52 | 8.29 | 4.14 | SAT456 |
| `S/2004 S 48` | published | Norse (Mundilfari) | 22.137 | 0.3740 | 161.90 | 162.07 | 1229.9 | 15.94 | 4.31 | 2.16 | SAT457 |
| `S/2023 S 36` | published | Norse (Mundilfari) | 22.231 | 0.3590 | 166.30 | 166.52 | 1237.6 | 16.80 | 2.90 | 1.45 | SAT455 |
| `Geirrod` | published | Norse (Kari) | 22.259 | 0.5390 | 154.40 | 154.51 | 1240.0 | 15.91 | 4.37 | 2.19 | SAT456 |
| `S/2023 S 35` | published | Norse (Mundilfari) | 22.270 | 0.1510 | 168.50 | 168.77 | 1240.8 | 16.80 | 2.90 | 1.45 | SAT455 |
| `S/2023 S 34` | published | Norse (Mundilfari) | 22.280 | 0.5110 | 168.80 | 168.92 | 1241.8 | 16.60 | 3.18 | 1.59 | 1,000-yr N-body refit |
| `S/2020 S 29` | published | Norse (Mundilfari) | 22.301 | 0.0470 | 169.10 | 169.38 | 1243.4 | 16.80 | 2.90 | 1.45 | SAT455 |
| `Fenrir` | published | Norse (Mundilfari) | 22.331 | 0.1370 | 164.50 | 164.70 | 1245.9 | 15.83 | 4.53 | 2.27 | SAT456 |
| `S/2004 S 50` | published | Norse (Mundilfari) | 22.345 | 0.4500 | 164.00 | 164.19 | 1247.2 | 16.36 | 3.55 | 1.78 | SAT457 |
| `S/2006 S 17` | published | Norse (Mundilfari) | 22.384 | 0.4250 | 168.70 | 168.97 | 1250.5 | 16.08 | 4.04 | 2.02 | SAT457 |
| `S/2004 S 49` | published | Norse (Mundilfari) | 22.399 | 0.4530 | 159.80 | 159.95 | 1251.7 | 15.94 | 4.31 | 2.16 | SAT457 |
| `S/2020 S 34` | published | Norse (Mundilfari) | 22.436 | 0.1540 | 160.60 | 160.75 | 1254.6 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2020 S 31` | published | Norse (Mundilfari) | 22.457 | 0.2380 | 163.80 | 163.99 | 1256.5 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2023 S 52` | published | Norse (Narvi) | 22.528 | 0.1240 | 146.20 | 146.28 | 1262.3 | 16.90 | 2.77 | 1.39 | SAT459 |
| `S/2023 S 43` | published | Norse (Mundilfari) | 22.564 | 0.2640 | 170.30 | 170.62 | 1265.6 | 16.40 | 3.49 | 1.74 | SAT455 |
| `S/2019 S 17` | published | Norse (Kari) | 22.723 | 0.5460 | 155.50 | 155.62 | 1279.0 | 15.92 | 4.35 | 2.18 | SAT457 |
| `Surtur` | published | Norse (Mundilfari) | 22.748 | 0.4480 | 168.40 | 168.67 | 1281.1 | 15.73 | 4.75 | 2.37 | SAT456 |
| `S/2006 S 18` | published | Norse (Mundilfari) | 22.761 | 0.1310 | 169.50 | 169.80 | 1282.1 | 16.11 | 3.99 | 1.99 | SAT457 |
| `S/2020 S 36` | published | Norse (Mundilfari) | 22.806 | 0.3360 | 168.80 | 169.08 | 1286.0 | 16.60 | 3.18 | 1.59 | SAT455 |
| `Loge` | published | Norse (Mundilfari) | 22.919 | 0.1910 | 168.10 | 168.36 | 1295.5 | 15.34 | 5.68 | 2.84 | SAT456 |
| `S/2020 S 33` | published | Norse (Mundilfari) | 22.922 | 0.5550 | 162.80 | 162.98 | 1295.8 | 16.90 | 2.77 | 1.39 | SAT455 |
| `Ymir` | published | Norse (Phoebe) | 22.956 | 0.3380 | 172.30 | 172.71 | 1298.7 | 12.31 | 22.93 | 11.47 | SAT456 |
| `S/2020 S 35` | published | Norse (Phoebe) | 23.030 | 0.2250 | 174.90 | 175.55 | 1305.0 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2019 S 19` | published | Norse (Kari) | 23.044 | 0.4580 | 151.80 | 151.90 | 1306.2 | 16.54 | 3.27 | 1.63 | SAT457 |
| `S/2019 S 18` | published | Norse (Kari) | 23.140 | 0.5090 | 154.60 | 154.71 | 1314.3 | 16.52 | 3.30 | 1.65 | SAT457 |
| `S/2004 S 21` | published | Norse (Kari) | 23.161 | 0.3940 | 153.20 | 153.31 | 1316.1 | 16.22 | 3.79 | 1.89 | SAT457 |
| `S/2004 S 39` | published | Norse (Mundilfari) | 23.192 | 0.1000 | 165.90 | 166.12 | 1318.7 | 16.22 | 3.79 | 1.89 | SAT457 |
| `S/2019 S 16` | published | Norse (Mundilfari) | 23.265 | 0.2500 | 162.00 | 162.17 | 1324.9 | 16.55 | 3.25 | 1.63 | SAT457 |
| `S/2004 S 53` | published | Norse (Mundilfari) | 23.280 | 0.2400 | 162.60 | 162.77 | 1326.2 | 16.11 | 3.99 | 1.99 | SAT457 |
| `S/2004 S 24` | published | Other Prograde | 23.338 | 0.0710 | 37.40 | 37.33 | 1331.3 | 15.95 | 4.29 | 2.15 | SAT457 |
| `S/2004 S 36` | published | Norse (Kari) | 23.391 | 0.6250 | 153.30 | 153.41 | 1335.8 | 16.23 | 3.77 | 1.89 | SAT457 |
| `S/2023 S 51` | published | Norse (Mundilfari) | 23.431 | 0.1910 | 163.30 | 163.48 | 1339.2 | 16.80 | 2.90 | 1.45 | SAT459 |
| `S/2020 S 45` | published | Norse (Phoebe) | 23.508 | 0.1990 | 172.80 | 173.24 | 1345.8 | 16.60 | 3.18 | 1.59 | SAT459 |
| `Thiazzi` | published | Norse (Mundilfari) | 23.578 | 0.5110 | 158.80 | 158.94 | 1351.8 | 15.87 | 4.45 | 2.23 | SAT456 |
| `S/2020 S 38` | published | Norse (Mundilfari) | 23.584 | 0.5130 | 159.70 | 159.85 | 1352.4 | 16.10 | 4.00 | 2.00 | SAT455 |
| `S/2019 S 20` | published | Norse (Kari) | 23.678 | 0.3540 | 156.00 | 156.12 | 1360.5 | 16.75 | 2.97 | 1.48 | SAT457 |
| `S/2020 S 37` | published | Norse (Phoebe) | 23.752 | 0.3440 | 174.80 | 175.43 | 1366.8 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2019 S 39` | published | Norse (Phoebe) | 23.785 | 0.0980 | 174.50 | 175.09 | 1369.6 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 40` | published | Norse (Mundilfari) | 23.786 | 0.4120 | 167.30 | 167.54 | 1369.8 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2006 S 19` | published | Norse (Phoebe) | 23.800 | 0.4670 | 175.50 | 176.25 | 1371.0 | 16.07 | 4.06 | 2.03 | SAT457 |
| `S/2019 S 40` | published | Norse (Mundilfari) | 24.088 | 0.0880 | 161.80 | 161.97 | 1395.9 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2019 S 42` | published | Norse (Mundilfari) | 24.112 | 0.1210 | 163.20 | 163.38 | 1398.0 | 15.91 | 4.37 | 2.19 | SAT455 |
| `S/2004 S 34` | published | Norse (Mundilfari) | 24.146 | 0.2790 | 168.30 | 168.56 | 1400.9 | 16.14 | 3.93 | 1.97 | SAT456 |
| `S/2020 S 39` | published | Norse (Mundilfari) | 24.262 | 0.3050 | 160.10 | 160.25 | 1411.1 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2019 S 41` | published | Norse (Mundilfari) | 24.494 | 0.2570 | 157.10 | 157.23 | 1431.3 | 16.90 | 2.77 | 1.39 | SAT455 |
| `Fornjot` | published | Norse (Mundilfari) | 24.937 | 0.2130 | 170.00 | 170.31 | 1470.4 | 14.80 | 7.29 | 3.64 | SAT456 |
| `S/2023 S 46` | published | Norse (Narvi) | 25.024 | 0.3136 | 143.78 | 143.63 | 1478.0 | 16.80 | 2.90 | 1.45 | 1,000-yr N-body refit |
| `S/2023 S 47` | published | Norse (Mundilfari) | 25.102 | 0.1010 | 162.50 | 162.67 | 1485.0 | 17.00 | 2.65 | 1.32 | SAT455 |
| `S/2004 S 51` | published | Norse (Mundilfari) | 25.207 | 0.2010 | 171.20 | 171.56 | 1494.4 | 16.10 | 4.00 | 2.00 | SAT457 |
| `S/2006 S 29` | published | Norse (Kari) | 25.212 | 0.2390 | 156.20 | 156.32 | 1494.8 | 16.42 | 3.46 | 1.73 | SAT455 |
| `S/2020 S 10` | published | Norse (Mundilfari) | 25.315 | 0.2960 | 165.60 | 165.81 | 1504.0 | 16.92 | 2.74 | 1.37 | SAT457 |
| `S/2020 S 42` | published | Norse (Mundilfari) | 25.329 | 0.5060 | 157.50 | 157.63 | 1505.3 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 9` | published | Norse (Mundilfari) | 25.409 | 0.5310 | 161.40 | 161.56 | 1512.4 | 16.07 | 4.06 | 2.03 | SAT457 |
| `S/2023 S 5` | published | Norse (Mundilfari) | 25.584 | 0.5990 | 168.80 | 169.08 | 1528.0 | 16.70 | 3.04 | 1.52 | SAT455 |
| `S/2020 S 41` | published | Norse (Mundilfari) | 25.876 | 0.4020 | 160.20 | 160.35 | 1554.4 | 16.60 | 3.18 | 1.59 | SAT455 |
| `S/2004 S 26` | published | Norse (Phoebe) | 26.098 | 0.1470 | 172.90 | 173.35 | 1574.3 | 15.74 | 4.73 | 2.36 | SAT456 |
| `S/2019 S 21` | published | Norse (Mundilfari) | 26.439 | 0.1550 | 171.90 | 172.29 | 1605.3 | 16.21 | 3.81 | 1.90 | SAT457 |
| `S/2004 S 52` | published | Norse (Mundilfari) | 26.446 | 0.2910 | 165.40 | 165.61 | 1605.9 | 16.46 | 3.39 | 1.70 | SAT457 |
| `S/2020 S 43` | published | Norse (Mundilfari) | 26.657 | 0.2030 | 164.60 | 164.80 | 1625.3 | 16.87 | 2.81 | 1.40 | SAT455 |
| `S/2019 S 43` | published | Norse (Mundilfari) | 26.664 | 0.2770 | 165.30 | 165.51 | 1625.9 | 16.50 | 3.33 | 1.67 | SAT455 |
| `S/2019 S 44` | published | Norse (Phoebe) | 26.797 | 0.5120 | 172.60 | 173.03 | 1638.1 | 16.40 | 3.49 | 1.74 | SAT455 |
| `S/2020 S 44` | published | Norse (Mundilfari) | 27.259 | 0.1990 | 168.50 | 168.77 | 1680.6 | 16.80 | 2.90 | 1.45 | SAT455 |

## Uranus (`14`)

| Name | Source | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | `R` (km) | Ephemeris / Epoch |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Francisco` | published | Other Retrograde | 4.276 | 0.1440 | 146.80 | 146.81 | 267.0 | 12.40 | 22.00 | 11.00 | URA117 |
| `Caliban` | published | Caliban | 7.167 | 0.2000 | 141.40 | 141.41 | 580.0 | 9.83 | 72.00 | 36.00 | URA117 |
| `u24108b` | extra public | Caliban | 7.841 | 0.2091 | 143.67 | 143.67 | 663.4 | 14.71 | 7.59 | 3.80 | 100,000-yr N-body |
| `Stephano` | published | Caliban | 7.951 | 0.2350 | 143.60 | 143.61 | 677.0 | 11.59 | 32.00 | 16.00 | URA117 |
| `S/2023 U 1` | published | Caliban | 7.977 | 0.2511 | 143.94 | 143.93 | 680.6 | 13.72 | 11.98 | 5.99 | 100,000-yr N-body refit |
| `u24112b` | extra public | Caliban | 7.978 | 0.2230 | 143.47 | 143.47 | 680.8 | 14.51 | 8.33 | 4.17 | 100,000-yr N-body |
| `Trinculo` | published | Other Retrograde | 8.503 | 0.2200 | 167.10 | 167.12 | 749.0 | 12.62 | 19.88 | 9.94 | URA117 |
| `u24112c` | extra public | Other Retrograde | 9.938 | 0.3867 | 162.96 | 162.97 | 946.5 | 14.81 | 7.25 | 3.63 | 100,000-yr N-body |
| `Sycorax` | published | Other Retrograde | 12.193 | 0.5200 | 157.00 | 157.01 | 1286.0 | 8.23 | 150.00 | 75.00 | URA117 |
| `Margaret` | published | Margaret | 14.425 | 0.6420 | 60.50 | 60.50 | 1655.0 | 12.61 | 20.00 | 10.00 | URA117 |
| `Prospero` | published | Other Retrograde | 16.221 | 0.4410 | 149.40 | 149.41 | 1974.0 | 10.62 | 50.00 | 25.00 | URA117 |
| `Setebos` | published | Other Retrograde | 17.520 | 0.5790 | 153.90 | 153.91 | 2215.0 | 10.75 | 47.00 | 23.50 | URA117 |
| `u24116a` | extra public | Other Retrograde | 17.695 | 0.4408 | 164.38 | 164.39 | 2248.8 | 14.51 | 8.33 | 4.17 | 100,000-yr N-body |
| `Ferdinand` | published | Other Retrograde | 20.421 | 0.3950 | 169.20 | 169.23 | 2788.0 | 12.50 | 21.00 | 10.50 | URA117 |

## Neptune (`8`)

| Name | Source | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | `R` (km) | Ephemeris / Epoch |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Nereid` | published | Nereid | 5.514 | 0.7510 | 5.10 | 4.78 | 360.1 | 4.00 | 340.00 | 170.00 | NEP105 |
| `Halimede` | published | Halimede | 16.590 | 0.5210 | 119.60 | 119.62 | 1879.0 | 10.19 | 61.00 | 30.50 | NEP104 |
| `Sao` | published | Sao | 22.240 | 0.2960 | 50.20 | 50.18 | 2919.0 | 11.10 | 40.00 | 20.00 | NEP104 |
| `S/2002 N 5` | published | Sao | 23.415 | 0.4330 | 46.30 | 46.27 | 3151.0 | 12.30 | 23.00 | 11.50 | NEP104 |
| `Laomedeia` | published | Sao | 23.500 | 0.4190 | 36.90 | 36.86 | 3168.0 | 11.10 | 40.00 | 20.00 | NEP104 |
| `Psamathe` | published | Neso | 47.647 | 0.4130 | 127.80 | 127.82 | 9149.0 | 11.21 | 38.00 | 19.00 | NEP104 |
| `Neso` | published | Neso | 49.898 | 0.4550 | 128.40 | 128.42 | 9805.0 | 10.22 | 60.00 | 30.00 | NEP104 |
| `S/2021 N 1` | published | Neso | 50.700 | 0.5030 | 135.20 | 135.23 | 10043.0 | 13.38 | 14.00 | 7.00 | NEP104 |
