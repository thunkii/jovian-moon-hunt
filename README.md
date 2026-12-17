# 17 New Moons of Jupiter


[Orbit Visualization](https://thunkii.github.io/jovian-moon-hunt/viz/jupiter_jmrd_3d_orbits.html)

[Sam's writeup](https://groups.io/g/mpml/topic/122798337)

Throughout 2026, Sam Deen, with assistance from K Ly and other members of the Asteroid Hunters Discord, found 17 new irregular moons of Jupiter in archival imagery from 2002 and 2003, primarily pointings from the Subaru Telescope (`T09`) Suprime-Cam and the Canada-France-Hawaii Telescope (`T14`) MegaCam, the latter during its commissioning. These images were taken by Scott Sheppard and Brett J. Gladman as part of their successful irregular moon search, but they missed many of the fainter satellites that have been identified more recently or not at all.

The vast majority of the search was conducted by hand, with Sam looking over the Subaru and CFHT pointings to identify moving targets, eliminate artifacts, asteroids, and other junk, and where possible, extending short-arc moons through later telescope imagery and ITF tracklets. This enabled the identification of over 60 new `JMRD*` moon candidates, of which 9 have one-opposition orbits from 2002 and 2003, and 8 were recovered to multi-year arcs that match none of the existing 115 published Jovian moons. The combined astrometry was submitted to the MPC by Sam on 15 December 2026, and is provided as-is in `data/astrometry/JMRD2 moons [CFHT|DECam|Subaru]_ades.psv`. 

In the final phase of the project, I (Maia K) used AI tools (Gemini 4 Neon, GPT-6.3 Astra, high thinking) to cross-check the Jovian moon discoveries via an automated archival search and N-body orbit fitter, contained in this repository. Doing so allowed the independent confirmation of 12 of the moon candidates, extended the orbital arcs of several moons, and allowed multi-year followup of `JMRD252` as well as an additional 2002 precovery of Jupiter LXIII. Whenever candidates were identified by AI, the astrometry and photometry was manually vetted and confirmed by Sam; some automated leads proved to be imaging artifacts.

All of these moons are tiny, with `H_v` greater than 16.5, and will likely not receive permanent names. 13 of the moons are in the Carme group, with 3 in the Ananke group (`JMRD257`, `JMRD256`, `JMRD263`), and one in the Himalia group (`JMRD223`).

All code and other files in this repo, excluding the submitted astrometry, are AI-generated. They are provided for the purposes of replication, documentation, and completeness. Instructions for recreating the moon searches are given in `REPLICATION.md`.

The orbital elements of the 8 long-arc moons are given in the table below as of **`2025-01-01 00:00 TDB`** (and in `data/orbits/jmrd_17_orbits.csv`). The 9 single-opposition moons observed in 2003 (arc length `19–30 d`) have their osculating `(a, e, i)` given at the 2003 epoch.

| Designation | Arc (d) | Obs | 2D RMS | 1D RMS | `a` (Mkm) | `e` | `i` (°) | `P` (d) | `H_v` | Family | Date Span |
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

