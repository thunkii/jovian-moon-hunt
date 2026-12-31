"""Pure-Python MPC 80-column to IAU ADES 2022 PSV conversion and parsing utilities."""

from __future__ import annotations

import csv
from datetime import datetime, timedelta, timezone
import math
from pathlib import Path
import re

PLANET_NAMES = {
    "M": "Mars",
    "J": "Jupiter",
    "S": "Saturn",
    "U": "Uranus",
    "N": "Neptune",
}

CENTURY_MAP = {
    "I": 1800,
    "J": 1900,
    "K": 2000,
}

MPC80_MODE_TO_ADES = {
    "C": "CCD",
    "B": "CMO",
    "M": "MIC",
    "A": "PHO",
    " ": "PHO",
    "P": "PHO",
    "S": "CCD",
    "V": "VID",
    "T": "TDI",
    "E": "ENC",
    "e": "ENC",
    "c": "CCD",
    "X": "PHO",
    "x": "PHO",
}

MPC80_ASTCAT_TO_ADES = {
    " ": "UNK",
    "1": "PS1_DR1",
    "2": "PS1_DR2",
    "a": "USNOA1",
    "b": "USNOSA1",
    "c": "USNOA2",
    "d": "USNOSA2",
    "g": "Tyc2",
    "i": "GSC1.1",
    "l": "ACT",
    "m": "GSCACT",
    "o": "USNOB1",
    "p": "PPM",
    "q": "UCAC4",
    "r": "UCAC2",
    "t": "PPMXL",
    "u": "UCAC3",
    "v": "NOMAD",
    "z": "GSC",
    "L": "2MASS",
    "N": "SDSS7",
    "R": "SSTRC4",
    "S": "URAT1",
    "U": "Gaia1",
    "V": "Gaia2",
    "W": "Gaia3",
    "X": "Gaia3E",
    "Z": "ATLAS2",
}

SPACE_UNIT_TO_SYS = {
    "1": "ICRF_KM",
    "2": "ICRF_AU",
}

CANONICAL_COLUMNS = (
    "permID",
    "provID",
    "trkSub",
    "mode",
    "stn",
    "obsTime",
    "ra",
    "dec",
    "rmsRA",
    "rmsDec",
    "rmsCorr",
    "astCat",
    "mag",
    "band",
    "sys",
    "ctr",
    "pos1",
    "pos2",
    "pos3",
    "disc",
    "notes",
    "ref",
    "subFrm",
)

CORE_COLUMNS = frozenset({"mode", "stn", "obsTime", "ra", "dec", "astCat"})

RIGHT_ALIGN_COLUMNS = frozenset({
    "mode",
    "ra",
    "dec",
    "rmsRA",
    "rmsDec",
    "rmsCorr",
    "mag",
    "band",
    "ctr",
    "pos1",
    "pos2",
    "pos3",
    "disc",
    "notes",
})

JMRD_STATIONS = frozenset({"T09", "T14", "W84", "T15"})


def is_our_jmrd_obs(line: str) -> bool:
    """Return True if an 80-col MPC line is one of our Gaia3-reduced JMRD observations."""
    if len(line) != 80 or line[14] == "s":
        return False
    if line[72:77].strip():
        return False
    stn = line[77:80].strip()
    if stn not in JMRD_STATIONS:
        return False
    if line[13] not in (" ", "I", "K"):
        return False
    cat_ch = line[71]
    if cat_ch in (" ", "W"):
        return True
    return stn == "T14" and int(line[15:19]) == 2003 and cat_ch == "V"


def jmrd_pos_rms(stn: str, yr: int) -> str:
    """Return the assumed JMRD per-axis positional uncertainty (arcsec), or blank if unset."""
    if stn == "T09":
        return "0.10"
    if stn == "T14":
        return "0.25" if yr == 2003 else "0.15"
    if stn == "W84":
        return "0.20"
    return ""


def load_our_jmrd_keys(jmrd_combined_path: str | Path) -> frozenset[tuple[str, str]]:
    """Return ``(col16_56, col78_80)`` keys for all of our JMRD observations."""
    keys: set[tuple[str, str]] = set()
    with Path(jmrd_combined_path).open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if is_our_jmrd_obs(line):
                keys.add((line[15:56], line[77:80]))
    return frozenset(keys)


def load_uncertainty_table(
    csv_path: str | Path,
) -> dict[str, dict[tuple[str, str], tuple[str, str, str]]]:
    """Load per-row ADES uncertainties keyed by ``{filename: {(mpc_key, stn_raw): (rmsRA, rmsDec, rmsCorr)}}``."""
    table: dict[str, dict[tuple[str, str], tuple[str, str, str]]] = {}
    with Path(csv_path).open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for lineno, row in enumerate(reader, 2):
            fname = row["file"].strip()
            mpc_key = row["mpc_key"]
            stn_raw = f"{row['stn'].strip():>3s}"
            rms_ra = row["rmsRA"].strip()
            rms_dec = row["rmsDec"].strip()
            rms_corr = row["rmsCorr"].strip()

            if not (rms_ra and rms_dec):
                raise ValueError(f"{csv_path}:{lineno}: both rmsRA and rmsDec must be non-empty")
            for label, val_s in (("rmsRA", rms_ra), ("rmsDec", rms_dec)):
                val = float(val_s)
                if not (math.isfinite(val) and val > 0.0):
                    raise ValueError(f"{csv_path}:{lineno}: invalid {label}={val_s!r}")
            if rms_corr:
                cval = float(rms_corr)
                if not (math.isfinite(cval) and -1.0 <= cval <= 1.0):
                    raise ValueError(f"{csv_path}:{lineno}: invalid rmsCorr={rms_corr!r}")

            per_file = table.setdefault(fname, {})
            key = (mpc_key, stn_raw)
            if key in per_file:
                raise ValueError(f"{csv_path}:{lineno}: duplicate uncertainty key {(fname, mpc_key, stn_raw)}")
            per_file[key] = (rms_ra, rms_dec, rms_corr)
    return table

_PERM_SAT_RE = re.compile(r"^([MJSUN])(\d{3})S$")
_PROV_SAT_RE = re.compile(r"^([IJK])(\d{2})([MJSUN])([0-9A-Za-z])(\d)0$")
_ISO_RE = re.compile(r"^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2}(?:\.\d+)?)Z$")


def _base62_digit(ch: str) -> int:
    if "0" <= ch <= "9":
        return ord(ch) - ord("0")
    if "A" <= ch <= "Z":
        return 10 + ord(ch) - ord("A")
    if "a" <= ch <= "z":
        return 36 + ord(ch) - ord("a")
    raise ValueError(f"Invalid base-62 digit: {ch!r}")


def unpack_mpc80_designation(col0_12: str) -> tuple[str, str, str]:
    """Unpack MPC80 columns 1-12 into ADES ``(permID, provID, trkSub)``.

    Exactly one of the returned three strings is non-empty.
    """
    if len(col0_12) != 12:
        raise ValueError(f"Expected 12-character designation slice, got {col0_12!r}")

    p1 = col0_12[0:5]
    p2 = col0_12[5:12]

    if p2.strip() == "":
        m_perm = _PERM_SAT_RE.match(p1)
        if m_perm:
            planet, num = m_perm.groups()
            return (f"{PLANET_NAMES[planet]} {int(num)}", "", "")

    if p1 == "    S":
        m_prov = _PROV_SAT_RE.match(p2)
        if m_prov:
            century_ch, yy, planet, tens_ch, units_ch = m_prov.groups()
            year = CENTURY_MAP[century_ch] + int(yy)
            seq = _base62_digit(tens_ch) * 10 + int(units_ch)
            return ("", f"S/{year} {planet} {seq}", "")

    trk_sub = col0_12.strip()
    if not trk_sub:
        raise ValueError(f"Empty designation in MPC80 columns 1-12: {col0_12!r}")
    return ("", "", trk_sub)


def mpc80_day_to_iso(yr: int, mo: int, day_str: str) -> str:
    """Convert MPC80 UTC date fields to ISO-8601 ``Z`` without inflating precision."""
    cleaned = day_str.strip()
    day_f = float(cleaned)
    day_int = int(math.floor(day_f))
    frac = day_f - day_int
    day_dec = len(cleaned.split(".")[1]) if "." in cleaned else 0
    base = datetime(yr, mo, day_int, tzinfo=timezone.utc)

    if day_dec >= 6:
        ms = int(round(frac * 86_400_000.0))
        dt = base + timedelta(milliseconds=ms)
        return f"{dt:%Y-%m-%dT%H:%M:%S}.{dt.microsecond // 1000:03d}Z"
    if day_dec == 5:
        tenths = int(round(frac * 864_000.0))
        dt = base + timedelta(milliseconds=tenths * 100)
        return f"{dt:%Y-%m-%dT%H:%M:%S}.{dt.microsecond // 100_000:1d}Z"

    secs = int(round(frac * 86_400.0))
    dt = base + timedelta(seconds=secs)
    return f"{dt:%Y-%m-%dT%H:%M:%S}Z"


def cal_to_mjd(yr: int, mo: int, day_float: float) -> float:
    """Convert proleptic Gregorian UTC calendar date + day fraction to MJD."""
    d_int = int(math.floor(day_float))
    frac = day_float - d_int
    a = (14 - mo) // 12
    y = yr + 4800 - a
    m = mo + 12 * a - 3
    jdn = d_int + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045
    return jdn - 2_400_001 + frac


def iso_to_mjd(obs_time: str) -> float:
    """Convert an ADES ISO-8601 UTC timestamp to MJD."""
    m = _ISO_RE.match(obs_time.strip())
    if not m:
        raise ValueError(f"Invalid ISO-8601 UTC timestamp: {obs_time!r}")
    yr, mo, dy, hh, mm = (int(g) for g in m.groups()[:5])
    ss = float(m.group(6))
    return cal_to_mjd(yr, mo, dy + (hh + mm / 60.0 + ss / 3600.0) / 24.0)


def mpc80_ra_dec_to_deg(
    ra_h_str: str,
    ra_m_str: str,
    ra_s_str: str,
    dec_sign_ch: str,
    dec_d_str: str,
    dec_m_str: str,
    dec_s_str: str,
) -> tuple[str, str]:
    """Convert MPC80 sexagesimal RA/Dec fields to formatted ADES decimal degree strings."""
    ra_s_clean = ra_s_str.strip()
    ra_dec = len(ra_s_clean.split(".")[1]) if "." in ra_s_clean else 0
    ra_deg = (int(ra_h_str) + int(ra_m_str) / 60.0 + float(ra_s_clean) / 3600.0) * 15.0
    ra_places = 6 if ra_dec >= 3 else (5 if ra_dec == 2 else 4)
    if round(ra_deg, ra_places) >= 360.0:
        ra_deg = 0.0

    if dec_sign_ch not in ("+", "-"):
        raise ValueError(f"Invalid declination sign: {dec_sign_ch!r}")
    dec_sign = -1.0 if dec_sign_ch == "-" else 1.0
    dec_s_clean = dec_s_str.strip()
    dec_dec = len(dec_s_clean.split(".")[1]) if "." in dec_s_clean else 0
    dec_deg = dec_sign * (int(dec_d_str) + int(dec_m_str) / 60.0 + float(dec_s_clean) / 3600.0)
    dec_places = 6 if dec_dec >= 2 else (5 if dec_dec == 1 else 4)
    if round(dec_deg, dec_places) == 0.0:
        dec_deg = 0.0

    return (f"{ra_deg:.{ra_places}f}", f"{dec_deg:.{dec_places}f}")


def _parse_space_coord(field: str, label: str) -> str:
    compact = field.replace(" ", "")
    if not compact:
        raise ValueError(f"Empty spacecraft coordinate {label}: {field!r}")
    if compact.startswith("+"):
        compact = compact[1:]
    val = float(compact)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite spacecraft coordinate {label}: {field!r}")
    return compact


def parse_mpc80_lines(
    lines: list[str],
    source_name: str = "<input>",
    *,
    jmrd_override: str | frozenset[tuple[str, str]] | None = None,
    row_uncertainties: dict[tuple[str, str], tuple[str, str, str]] | None = None,
) -> tuple[list[dict[str, str]], dict[str, int]]:
    """Parse MPC80 lines (including paired ``S``/``s`` spacecraft records) into ADES row dicts.

    When ``jmrd_override`` is ``"direct"``, rows passing :func:`is_our_jmrd_obs` are tagged
    with ``astCat="Gaia3"`` and :func:`jmrd_pos_rms`. When ``jmrd_override`` is a key set
    from :func:`load_our_jmrd_keys`, matching ``(line[15:56], line[77:80])`` rows receive
    the same enrichment. When ``row_uncertainties`` is supplied, every entry must match a
    source row and populates ``rmsRA``, ``rmsDec``, and ``rmsCorr``.
    """
    if jmrd_override is not None and jmrd_override != "direct" and not isinstance(jmrd_override, (set, frozenset)):
        raise ValueError(f"Unsupported jmrd_override: {jmrd_override!r}")

    non_blank: list[tuple[int, str]] = []
    for lineno, raw in enumerate(lines, 1):
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if len(line) != 80:
            raise ValueError(f"{source_name}:{lineno}: expected 80 characters, got {len(line)}: {line!r}")
        non_blank.append((lineno, line))

    rows: list[dict[str, str]] = []
    merged_space_pairs = 0
    jmrd_enriched = 0
    rms_rows = 0
    matched_unc_keys: set[tuple[str, str]] = set()
    idx = 0

    while idx < len(non_blank):
        lineno, line = non_blank[idx]
        mode_ch = line[14]

        if mode_ch == "s":
            raise ValueError(f"{source_name}:{lineno}: orphan spacecraft continuation line 's': {line!r}")
        if mode_ch not in MPC80_MODE_TO_ADES:
            raise ValueError(f"{source_name}:{lineno}: unmapped MPC80 col15 mode {mode_ch!r}: {line!r}")

        cat_ch = line[71]
        if cat_ch not in MPC80_ASTCAT_TO_ADES:
            raise ValueError(f"{source_name}:{lineno}: unmapped MPC80 col72 astCat code {cat_ch!r}: {line!r}")

        perm_id, prov_id, trk_sub = unpack_mpc80_designation(line[0:12])
        yr = int(line[15:19])
        mo = int(line[20:22])
        day_str = line[23:32]
        obs_time = mpc80_day_to_iso(yr, mo, day_str)
        ra_str, dec_str = mpc80_ra_dec_to_deg(
            line[32:34],
            line[35:37],
            line[38:44],
            line[44],
            line[45:47],
            line[48:50],
            line[51:56],
        )

        mag = line[65:70].strip()
        if mag:
            mag_val = float(mag)
            if not math.isfinite(mag_val):
                raise ValueError(f"{source_name}:{lineno}: non-finite magnitude {mag!r}")

        # ADES requires a band with a magnitude and forbids a band on its own.
        band = (line[70].strip() or "UNK") if mag else ""
        stn = line[77:80].strip()
        if not stn:
            raise ValueError(f"{source_name}:{lineno}: blank observatory code")

        row_key = (line[15:56], line[77:80])
        if jmrd_override == "direct":
            enrich = is_our_jmrd_obs(line)
        elif isinstance(jmrd_override, (set, frozenset)):
            enrich = row_key in jmrd_override
        else:
            enrich = False

        unc = row_uncertainties.get(row_key) if row_uncertainties else None
        if enrich and unc is not None:
            raise ValueError(f"{source_name}:{lineno}: conflicting jmrd_override and row_uncertainties for {row_key}")

        if enrich:
            ast_cat = "Gaia3"
            rms = jmrd_pos_rms(stn, yr)
            rms_ra = rms
            rms_dec = rms
            rms_corr = ""
            jmrd_enriched += 1
        elif unc is not None:
            ast_cat = MPC80_ASTCAT_TO_ADES[cat_ch]
            rms_ra, rms_dec, rms_corr = unc
            matched_unc_keys.add(row_key)
        else:
            ast_cat = MPC80_ASTCAT_TO_ADES[cat_ch]
            rms_ra = ""
            rms_dec = ""
            rms_corr = ""

        if rms_ra:
            rms_rows += 1

        disc = "*" if line[12] == "*" else ""
        note1 = line[13]
        notes = note1 if (note1.isascii() and note1.isalpha()) else ""
        ref = line[72:77].strip()

        sys_code = ""
        ctr = ""
        pos1 = ""
        pos2 = ""
        pos3 = ""

        if mode_ch == "S":
            if idx + 1 >= len(non_blank):
                raise ValueError(f"{source_name}:{lineno}: missing 's' continuation line after 'S'")
            next_lineno, next_line = non_blank[idx + 1]
            if next_line[14] != "s":
                raise ValueError(
                    f"{source_name}:{next_lineno}: expected 's' continuation after 'S' on line {lineno}"
                )
            if next_line[0:12] != line[0:12]:
                raise ValueError(
                    f"{source_name}:{next_lineno}: designation mismatch in S/s pair: "
                    f"{line[0:12]!r} vs {next_line[0:12]!r}"
                )
            if next_line[15:32] != line[15:32]:
                raise ValueError(
                    f"{source_name}:{next_lineno}: epoch mismatch in S/s pair: "
                    f"{line[15:32]!r} vs {next_line[15:32]!r}"
                )
            if next_line[77:80] != line[77:80]:
                raise ValueError(
                    f"{source_name}:{next_lineno}: station mismatch in S/s pair: "
                    f"{line[77:80]!r} vs {next_line[77:80]!r}"
                )
            unit_ch = next_line[32]
            if unit_ch not in SPACE_UNIT_TO_SYS:
                raise ValueError(f"{source_name}:{next_lineno}: unsupported spacecraft unit code {unit_ch!r}")
            sys_code = SPACE_UNIT_TO_SYS[unit_ch]
            ctr = "399"
            pos1 = _parse_space_coord(next_line[34:45], "pos1")
            pos2 = _parse_space_coord(next_line[46:57], "pos2")
            pos3 = _parse_space_coord(next_line[58:69], "pos3")
            merged_space_pairs += 1
            idx += 2
        else:
            idx += 1

        row = {
            "permID": perm_id,
            "provID": prov_id,
            "trkSub": trk_sub,
            "mode": MPC80_MODE_TO_ADES[mode_ch],
            "stn": stn,
            "obsTime": obs_time,
            "ra": ra_str,
            "dec": dec_str,
            "rmsRA": rms_ra,
            "rmsDec": rms_dec,
            "rmsCorr": rms_corr,
            "astCat": ast_cat,
            "mag": mag,
            "band": band,
            "sys": sys_code,
            "ctr": ctr,
            "pos1": pos1,
            "pos2": pos2,
            "pos3": pos3,
            "disc": disc,
            "notes": notes,
            "ref": ref,
            # A records identify the original submission frame, not a request to precess.
            "subFrm": "B1950.0" if mode_ch == "A" else "",
        }
        for col, val in row.items():
            if "|" in val or "\n" in val or "\r" in val:
                raise ValueError(f"{source_name}:{lineno}: illegal delimiter in {col}: {val!r}")
        rows.append(row)

    if row_uncertainties:
        unused = set(row_uncertainties) - matched_unc_keys
        if unused:
            raise ValueError(f"{source_name}: {len(unused)} unmatched row_uncertainties keys, e.g. {sorted(unused)[:3]}")

    stats = {
        "input_records": len(non_blank),
        "output_rows": len(rows),
        "merged_space_pairs": merged_space_pairs,
        "jmrd_enriched": jmrd_enriched,
        "rms_rows": rms_rows,
    }
    return rows, stats


def select_psv_columns(rows: list[dict[str, str]]) -> list[str]:
    """Return canonical ADES columns needed for ``rows`` (always keeping core columns)."""
    return [
        col
        for col in CANONICAL_COLUMNS
        if col in CORE_COLUMNS or any(r.get(col, "") for r in rows)
    ]


def format_ades_psv(rows: list[dict[str, str]], columns: list[str] | None = None) -> str:
    """Format ADES row dicts as an aligned ADES 2022 PSV string (UTF-8, LF-only)."""
    cols = columns if columns is not None else select_psv_columns(rows)
    widths = {
        col: max([len(col)] + [len(r.get(col, "")) for r in rows])
        for col in cols
    }

    def _fmt_cell(col: str, val: str) -> str:
        if "|" in val or "\n" in val or "\r" in val:
            raise ValueError(f"Illegal delimiter in ADES field {col}: {val!r}")
        w = widths[col]
        return f"{val:>{w}s}" if col in RIGHT_ALIGN_COLUMNS else f"{val:<{w}s}"

    out = ["# version=2022"]
    out.append("|".join(f"{col:<{widths[col]}s}" for col in cols).rstrip())
    for r in rows:
        out.append("|".join(_fmt_cell(col, r.get(col, "")) for col in cols).rstrip())
    return "\n".join(out) + "\n"


def convert_mpc80_file_to_ades_psv(
    path: str | Path,
    *,
    jmrd_override: str | frozenset[tuple[str, str]] | None = None,
    row_uncertainties: dict[tuple[str, str], tuple[str, str, str]] | None = None,
) -> tuple[str, list[str], dict[str, int]]:
    """Read an MPC80 file and return ``(psv_text, columns, stats)``."""
    p = Path(path)
    with p.open("r", encoding="utf-8") as fh:
        lines = fh.readlines()
    rows, stats = parse_mpc80_lines(
        lines,
        source_name=str(p),
        jmrd_override=jmrd_override,
        row_uncertainties=row_uncertainties,
    )
    cols = select_psv_columns(rows)
    return format_ades_psv(rows, cols), cols, stats


def parse_ades_psv(source: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    """Parse an ADES 2022 PSV string or file path into ``(columns, row_dicts)``."""
    if isinstance(source, Path):
        text = source.read_text(encoding="utf-8")
    else:
        text = source
    lines = text.splitlines()
    if not lines or lines[0].strip() != "# version=2022":
        raise ValueError("Missing '# version=2022' header line")

    cols: list[str] | None = None
    rows: list[dict[str, str]] = []
    for lineno, line in enumerate(lines[1:], 2):
        if not line.strip() or line.startswith("#") or line.startswith("!"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if cols is None:
            cols = parts
            if len(cols) != len(set(cols)):
                raise ValueError(f"Line {lineno}: duplicate column names: {cols}")
            continue
        if len(parts) != len(cols):
            raise ValueError(f"Line {lineno}: expected {len(cols)} columns, got {len(parts)}: {line!r}")
        rows.append(dict(zip(cols, parts)))

    if cols is None:
        raise ValueError("No column header row found in ADES PSV")
    return cols, rows
