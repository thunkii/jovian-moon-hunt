# Updating the Jovian catalog from ADES

Use [`pipelines/update_external_moons.py`](pipelines/update_external_moons.py) for **one public report at a time**. A report may contain multiple candidates, observatories and files. You can also add positions to an existing external candidate. The pipeline fits the complete arcs locally; it does not import a source’s orbit as a solution.

Use a clean checkout and the [Python 3.10+ environment](REPLICATION.md#environment-setup), with `cc` (C99 and libm; e.g. Xcode Command Line Tools or GCC) on macOS/Linux. Run from the repository root with the environment activated. No network access or precompiled integrator is needed within the bundled dates. ADES-only imports need no private `work/` files. To import ITF positions directly, supply a local MPC80 file.

## Quick start

If each `trkSub` is already the first verified ITF tracklet for a separate candidate:

```bash
python pipelines/update_external_moons.py report.psv --itf-names \
  --credit 'Author name, survey' --url 'https://example.org/report' \
  --output work/report-preview
```

Replace the example credit and URL with the actual attribution and HTTPS report permalink. Choose **one** identity option:

- `--itf-names`: as above. Do not use this for arbitrary public designations or nightly labels.
- `--public-names`: one candidate per `trkSub`, **only if you have checked and found no linked ITF tracklet**. The public ID is provisional and is explicitly marked public, not ITF, in the crosswalk.
- `--metadata report.json`: group nightly IDs, select the earliest verified ITF ID, retain a different public ID, refit an existing candidate, or provide optional fit inputs. See below.

Without `--output` or `--apply`, the command builds and validates in a temporary directory and prints a summary only. `--output` takes a **new** directory and writes only changed files there, with repository-relative paths. The preview is an overlay, not a new checkout. For example:

```bash
diff -u SOURCES.md work/report-preview/SOURCES.md
open work/report-preview/viz/jupiter_jmrd_3d_orbits.html  # macOS; or open in a browser
```

Check object identities, source links, new vs. repeated observations, arc, residuals, family, mean elements and size. If satisfied, **rerun the same command replacing `--output work/report-preview` with `--apply`**. The pipeline rebuilds from the inputs. It finishes the entire batch before replacing files, checks for concurrent catalog changes and rolls back completed replacements on a normal installation error. Do not run concurrent writers. It does not commit, publish, submit to the MPC or edit the original JMRD submissions.

```bash
python pipelines/build_ades_psv.py --check
python -m unittest discover -s tests -v
git diff --stat
git -c core.whitespace=cr-at-eol diff --check
```

For a safe offline smoke test, replay the already-cataloged table. Expect “No new observations”; nothing is replaced:

```bash
python pipelines/update_external_moons.py data/astrometry/extra_unpublished_moons.psv \
  --itf-names --credit 'Catalog replay' --url 'https://github.com/thunkii/jovian-moon-hunt'
```

## Inputs

Use UTF-8 ADES optical PSV (2017 or 2022; `#`/`!` context and repeated headers accepted) or a single-line-per-record CSV with the same field names. A header and one example row, **not** enough for a fit:

```text
# version=2022
trkSub|mode|stn|obsTime|ra|dec|astCat|mag|band|rmsRA|rmsDec|rmsCorr
EMv24a|CCD|W84|2017-03-24T06:19:06.096Z|197.184358|-5.055072|Gaia3|24.19|r|0.197|0.197|
```

Required: `trkSub`, `mode`, `stn`, `obsTime` (UTC `Z`), `ra` and `dec` (decimal degrees, ICRS), `astCat`. Use an unnumbered candidate, no `permID`/`provID`, no satellite observer or frame override. Input labels and final MPC names must be 1–8 ASCII alphanumerics. Supply `mag` and `band` together (e.g. `Sr` becomes `r`, `VR` becomes `w`); omit both for unmeasured photometry. Supply both positive per-axis uncertainties in arcseconds or neither; correlation is optional. Unsupported columns, catalogs, modes and malformed rows are errors, not silently discarded. See [intake definitions](jovian_moons/ades_input.py).

All files in a command share a credit and URL. Only include the reviewed rows; **every** `trkSub` in all files must be assigned exactly once. A label repeated across files refers to the same set of observations. Filter out other objects first. Preserve the original tables and stack/exposure metadata separately: generated PSV files are interoperable exports at MPC80 precision, not lossless copies.

## Mapping a Skydex-style report

For example, extract only the [EMv24](https://skydex.org/jupiter-forty-one-moon-candidates) positions with their headers from the original tables. Save this as `report.json`:

```json
{
  "EMv24": {
    "rows": ["EMv24a", "EMv24b", "EMv24c", "EMv24d", "EMv24e"],
    "itf": {"K705520": "2022-08-30T04:18:20.160Z"}
  }
}
```

```bash
python pipelines/update_external_moons.py emv24.psv --metadata report.json \
  --credit 'Skydex (Eric Michael Magvas)' \
  --url 'https://skydex.org/jupiter-forty-one-moon-candidates'
```

This object is already in the catalog, so the example should report ten shared measurements. The earlier 2017 observations are not the first ITF linkage. For multiple files, list them all before `--metadata`. For multiple moons, add sibling entries, for example:

```json
{
  "Public42": {
    "rows": ["P42a", "P42b", "P42c"],
    "itf": {"Later42": "2023-11-02T01:20:30Z", "First42": "2019-05-05T10:01:00Z"},
    "H_V": 17.8
  },
  "Other7": {"itf": {}},
  "Follow8": {"target": "K705520", "rows": ["Follow8a", "Follow8b"]}
}
```

- Keys are the public IDs (letters, digits, `-`, `_`, `.`; start with a letter or digit). `rows` defaults to the key itself. Nightly suffixes are **not** guessed or promoted to independent ITF aliases.
- `itf` maps each **verified** ITF ID to the UTC time of its first valid matching observation. Earliest time wins, regardless of order; exclude archival precoveries. An explicit `{}` means no match. These entries describe identities, **not** extra astrometry. To include tracklet measurements, use `itf_rows` below or supply them as ADES in `rows`, not both.
- `target` is the current primary name of an existing external candidate. Supply it explicitly for new measurements, even if the new public ID is identical. This refits the master observations plus the additions. Omit `itf` if there are no new matches. If supplying new ITF IDs, include the current primary and its first matched time too. An earlier primary, a public-only candidate’s first ITF identification, a cross-source merger, or a published/JMRD recovery needs separate identity review; this command does not rename or merge catalog objects.
- Optional `seed`: six numbers `[x,y,z,vx,vy,vz]`, Jupiter-system-relative ICRF, AU and AU/day, **JD 2460676.5 TDB**. Use if the blind search fails; it is refined against all positions. An extension otherwise starts from the previous state. `H_V` is an optional positive absolute magnitude override; otherwise use the median H–G estimate (`G=0.15`) or previous value if no usable photometry. Diameters assume 4% albedo.
- Review automatic osculating-element family assignments against the means. Optional `group` is `Himalia`, `Carpo`, `Other Prograde`, `Ananke`, `Pasiphae` or `Carme`. Optional Ananke `subgroup` is `Core Ananke`, `Euporie`, `Iocaste`, `Hermippe` or `null`. Existing labels are retained unless overridden. Set overrides before installing: a replay with no new measurements does not change metadata.

## Pulling tracklets from a local ITF

Keep only the author's positions in the ADES table. For example, with the ten EMv81 measurements in `emv81.psv`, save this as `report.json`:

```json
{
  "EMv81": {
    "rows": ["EMv81a", "EMv81b", "EMv81c", "EMv81d", "EMv81e"],
    "itf_rows": ["j3124c3"]
  }
}
```

```bash
python pipelines/update_external_moons.py emv81.psv --metadata report.json \
  --itf-file work/ITF_moons_2026-12-22.txt \
  --credit 'Skydex (Eric Magvas)' --url https://skydex.org/jupiter-moon-candidate-emv81
```

Use your own local path. This example pulls two positions from station `269` and should skip all 12 exposures on replay. No conversion or hand-entered tracklet time is needed.

- `itf_rows` selects **all** records with each exact, case-sensitive ID in columns 1–12. Only request verified linkages. Each ID can be requested once per batch. Missing IDs or malformed matching records stop the import; unrelated records and notes are ignored. If only some rows are appropriate, use a reviewed MPC80 extract.
- The earliest observation of each selected tracklet supplies its `itf` date. You can still use `itf` for other identity-only links. If you also give a selected ID's date, it must agree within one second; the file date wins. The existing primary-name and `target` rules still apply.
- Use `"rows": []` for a candidate with only ITF additions. Omit the positional ADES arguments if the whole batch is ITF-only. `--itf-names` does **not** request local observations.
- Only the designation is rewritten in each retained MPC80 record. The pipeline preserves the original precision, flags and catalog code, assigns no invented uncertainties, and records `itf_rows` and the local file's `itf_sha256` in `external_updates`. Keep that input snapshot for replay.

## Choosing a reduction

For an exposure measured both by Magvas and in a verified ITF tracklet, use the ITF position. **Exception:** keep the better reduction for pre-2018 Sheppard astrometry, which can be off by about 1″. Check who measured the tracklet, not just the telescope or observation date. Compare every frame in a stack, not just its reference time. Omit the overlapping stack if using the tracklet. Supply the selected measurements, not both alternatives. For overlapping exposures, existing catalog rows win, then requested `itf_rows`, then new ADES rows. An `itf` mapping alone never fetches or substitutes positions.

The [replacement table](data/astrometry/itf_replacements.csv) prevents the December 2026 superseded stacks from re-entering on replay. For any new replacement of already fitted positions, review the affected arc and uncertainty rows separately; this importer only adds measurements.

## What gets checked and generated

1. Check aliases against the catalog and [crosswalk](catalog/TRACKLET_CROSSWALK.md). Screen repeated exposures within two seconds at the same station (also `807`/`W84` and `568`/`T09`/`T14`). For the same object and positions within 3″, the existing or first reduction wins. Conflicts or a close overlap with another object stop the batch. **Review image stacks manually**: shared frames with different mean times can evade this check. The pipeline neither searches the entire ITF nor establishes discovery priority.
2. Fit the stored MPC80 positions (native precision for ITF; six decimal places of day, millisecond of RA time, hundredth of an arcsecond in Dec for ADES). Require at least four observations, two oppositions separated by a gap >120 days, a bound full-rank fit, 2D RMS ≤1″ and peak residual ≤3″. No clipping. Per-row uncertainties and correlations are preserved for export, not used as weights. Close matches to other master states at the 2025 epoch (within 0.002 AU **and** 0.00003 AU/day) require review. This screen cannot prove an identification or uniqueness.
3. Integrate each changed orbit for 1,000 years with the catalog’s fourth-order Yoshida model. Reject unstable trajectories. Unchanged fits and means are retained. A successful fit and survival check are **not** MPC confirmation.
4. Rebuild the master and external MPC80/ADES files, uncertainty sidecar, epoch and mean JSON/CSV, mean Markdown, source table and totals, crosswalk CSV/Markdown, viewer atlas, standalone Jupiter viewer and launcher. Family plots read the mean catalog directly. Each affected master JSON row records `external_updates` with credit, URL, input SHA-256 hashes, labels, mappings, supplied overrides and counts. Replaying unchanged positions does not add records, uncertainty rows or credits.

## Dates and stations

The bundled fit vectors cover approximately **2001-11-01 through 2026-02-22 UTC**. The fitter checks the common interpolation interval including light time; it will not extrapolate. For newer observations fetch a separate bundle once (network required), allowing at least 20 days of grid margin after the latest point, retaining the 2025 epoch and the whole old arc:

```bash
mkdir -p work
python -c 'from jovian_moons.ephemeris import fetch_planetary_npz; fetch_planetary_npz("work/extended.npz", start="2001-11-01", stop="2028-03-01")'
```

Add `--vectors work/extended.npz` to both preview and apply. Do not overwrite the historical survey bundle. Ground sites supported by the checked-in geometry: `269`, `304`, `309`, `568`, `675`, `807`, `T09`, `T14`, `T15`, `W84`, `X11`. For an unknown site, verify and add its MPC observatory constants before attempting a fit; never substitute a nearby station.
