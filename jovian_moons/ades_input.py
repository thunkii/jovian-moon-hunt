"""Read ground-based ADES and local ITF measurements for external candidate updates."""

from __future__ import annotations

import csv
from datetime import datetime
import hashlib
import math
from pathlib import Path
import re

from .ades import (
    CANONICAL_COLUMNS, CORE_COLUMNS, MPC80_ASTCAT_TO_ADES, MPC80_MODE_TO_ADES,
    iso_to_mjd, parse_mpc80_lines, unpack_mpc80_designation,
)
from .mpc import format_mpc80_line

_REQUIRED = CORE_COLUMNS | {"trkSub"}
# Keep ancillary fields (notably stack identifiers) in the input rows. Never
# silently ignore misspelled uncertainty columns or coordinate/unit overrides.
_COLUMNS = set(CANONICAL_COLUMNS) | {
    "obsID", "obsSubID", "trkID", "trkMPC", "prog", "remarks", "subFmt",
    "rmsTime", "precTime", "precRA", "precDec", "rmsMag", "fltr", "photCat",
    "photAp", "logSNR", "seeing", "exp", "rmsFit", "nStars", "uncTime",
}
_MODE = {MPC80_MODE_TO_ADES[c]: c for c in "CBMPVTE"}
_CATALOG = {name: code for code, name in MPC80_ASTCAT_TO_ADES.items()}
_BAND = {f"S{b}": b for b in "ugriz"} | {"VR": "w", "UNK": " "}


def _check_name(name: str) -> None:
    if not re.fullmatch(r"[A-Za-z0-9]{1,8}", name):
        raise ValueError(f"invalid trkSub/name {name!r}: expected 1–8 ASCII letters or digits")
    if not unpack_mpc80_designation(f"{name:>12}")[2]:
        raise ValueError(f"{name!r} would be interpreted as a packed satellite designation")


def _number(row: dict[str, str], key: str) -> float:
    text = row[key]
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", text) or not math.isfinite(float(text)):
        raise ValueError(f"invalid decimal {key}={text!r}")
    return float(text)


def _validate(row: dict[str, str]) -> None:
    for key in sorted(_REQUIRED):
        if not row[key]:
            raise ValueError(f"missing {key}")
    _check_name(row["trkSub"])
    if row.get("permID") or row.get("provID"):
        raise ValueError("expected an unnumbered candidate (trkSub only, no permID or provID)")
    if any(row.get(k) for k in ("sys", "ctr", "pos1", "pos2", "pos3", "subFrm")):
        raise ValueError("only fixed ground stations and standard ICRS coordinates are supported")
    if not re.fullmatch(r"[0-9A-Z][0-9]{2}", row["stn"]):
        raise ValueError(f"invalid stn={row['stn']!r}")
    if row["mode"] not in _MODE:
        raise ValueError(f"unsupported optical mode={row['mode']!r}")
    if row["astCat"] not in _CATALOG:
        raise ValueError(f"unsupported astCat={row['astCat']!r}")
    stamp = row["obsTime"]
    try:
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d{1,6})?Z", stamp, re.ASCII):
            raise ValueError
        utc = datetime.fromisoformat(stamp[:19])  # Check calendar, including leap years.
        # Keep a four-digit MPC year even when rounding carries into January.
        if not 1000 <= utc.year < 9999:
            raise ValueError
    except ValueError as exc:
        raise ValueError(f"invalid UTC obsTime={stamp!r}, expected YYYY-MM-DDThh:mm:ss[.ffffff]Z") from exc
    if not 0 <= _number(row, "ra") < 360:
        raise ValueError("ra must be in [0, 360) degrees")
    if not -90 <= _number(row, "dec") <= 90:
        raise ValueError("dec must be in [-90, 90] degrees")

    if any(row.get(k) for k in ("rmsRA", "rmsDec", "rmsCorr")):
        if not row.get("rmsRA") or not row.get("rmsDec"):
            raise ValueError("positional uncertainties require both rmsRA and rmsDec")
    for key in ("rmsRA", "rmsDec", "rmsMag", "rmsTime"):
        if row.get(key) and _number(row, key) <= 0:
            raise ValueError(f"{key} must be positive")
    if row.get("rmsCorr") and not -1 <= _number(row, "rmsCorr") <= 1:
        raise ValueError("rmsCorr must be in [-1, 1]")
    if any(row.get(k) for k in ("mag", "band", "rmsMag")):
        if not row.get("mag") or not row.get("band"):
            raise ValueError("photometry requires both mag and band")
        mag = _number(row, "mag")
        if len(f"{mag:.2f}") > 5:
            raise ValueError("mag outside MPC80 range")
        if row["band"] not in _BAND and not re.fullmatch(r"[a-zA-Z]", row["band"]):
            raise ValueError(f"unsupported band={row['band']!r}")
    if row.get("disc") not in (None, "", "*"):
        raise ValueError("disc must be blank or '*'")
    if not re.fullmatch(r"[A-Za-z]?", row.get("notes", "")):
        raise ValueError("notes must be blank or one MPC letter")
    if not re.fullmatch(r"[!-~]{0,5}", row.get("ref", "")) or "|" in row.get("ref", ""):
        raise ValueError("ref must fit five MPC columns")


def read_candidates(path: Path) -> dict[str, list[dict[str, str]]]:
    """Read ADES 2017/2022 PSV or single-line CSV records grouped by exact trkSub.

    Retain the original decimal strings, including uncertainty precision. No
    inference of shared identities from nightly suffixes, sorting or deduplication.
    """
    groups: dict[str, list[dict[str, str]]] = {}
    columns = None
    delimiter = None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for n, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line or line.startswith("!"):
                continue
            try:
                if line.startswith("#"):
                    version = re.fullmatch(r"#\s*version\s*=\s*(.*)", line)
                    if version and version[1] not in ("2017", "2022"):
                        raise ValueError(f"unsupported ADES version {version[1]!r}")
                    continue
                if delimiter is None:
                    delimiter = "|" if "|" in line else ","
                parts = line.split("|") if delimiter == "|" else next(csv.reader([line], strict=True))
                parts = [part.strip() for part in parts]
                if columns is None or {"obsTime", "ra", "dec"}.issubset(parts):
                    if len(set(parts)) != len(parts) or not all(parts):
                        raise ValueError("duplicate or empty column name")
                    if missing := _REQUIRED.difference(parts):
                        raise ValueError(f"missing required columns: {sorted(missing)}")
                    if unknown := set(parts) - _COLUMNS:
                        raise ValueError(f"unsupported columns: {sorted(unknown)}")
                    columns = parts
                    continue
                if len(parts) != len(columns):
                    raise ValueError(f"expected {len(columns)} fields, got {len(parts)}")
                row = dict(zip(columns, parts))
                _validate(row)
                groups.setdefault(row["trkSub"], []).append(row)
            except (ValueError, csv.Error) as exc:
                raise ValueError(f"{path}:{n}: {exc}") from exc
    if not groups:
        raise ValueError(f"{path}: no ADES observations")
    return groups


def read_itf(path: Path, tags: set[str]) -> tuple[dict[str, list[dict[str, str]]], str]:
    """Select exact MPC80 designations in one pass over a local, possibly annotated ITF."""
    groups = {tag: [] for tag in tags}
    wanted = {tag.encode("ascii"): tag for tag in tags}
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for n, raw in enumerate(stream, 1):
            digest.update(raw)
            tag = wanted.get(raw[:12].strip())
            if tag is None:
                continue
            try:
                line = raw.rstrip(b"\r\n").decode("ascii")
                if not re.fullmatch(r"[ -~]{80}", line):
                    raise ValueError("expected an 80-column MPC80 record")
                if line[12] not in " *" or line[14] not in _MODE.values() or line[72:77].lower() == "synth":
                    raise ValueError("expected a ground-based optical observation")
                # The exporter converts sexagesimal fields arithmetically, so
                # check component ranges here (e.g. 81 arcminutes is not valid).
                if (not re.fullmatch(r"\d{4} \d\d \d\d\.\d+ *", line[15:32])
                        or not re.fullmatch(r"(?:[01]\d|2[0-3]) [0-5]\d [0-5]\d(?:\.\d+)? *", line[32:44])
                        or not re.fullmatch(r"[+-]\d\d [0-5]\d [0-5]\d(?:\.\d+)? *", line[44:56])):
                    raise ValueError("invalid MPC80 date or coordinates")
                rows, _ = parse_mpc80_lines([line])
                row = rows[0]
                _validate(row)
                # Conversion to ADES rounds times/angles and drops program codes.
                # Keep the original for fitting and export, not a round trip.
                row["_mpc80"] = line
                groups[tag].append(row)
            except ValueError as exc:
                raise ValueError(f"{path}:{n}: {tag}: {exc}") from exc
    missing = sorted(tag for tag, rows in groups.items() if not rows)
    if missing:
        raise ValueError(f"{path}: missing ITF tracklets: {missing}")
    return groups, digest.hexdigest()


def mpc_line(row: dict[str, str], name: str) -> str:
    """Project a validated input row to MPC80 under a reviewed candidate name."""
    _check_name(name)
    if "_mpc80" in row:
        return f"{name:>12}" + row["_mpc80"][12:]
    line = format_mpc80_line(
        name, iso_to_mjd(row["obsTime"]), float(row["ra"]), float(row["dec"]),
        stn=row["stn"], cat=_CATALOG[row["astCat"]], note=row.get("notes") or " ",
        discovery=row.get("disc") == "*",
    )
    # The shared formatter writes CCD and tenths; preserve optical mode and
    # hundredths from external measurements, including Skydex's Sloan Sr → r.
    phot = "      "
    if row.get("mag"):
        band = _BAND.get(row["band"], row["band"])
        phot = f"{float(row['mag']):5.2f}{band}"
    return (
        f"{line[:14]}{_MODE[row['mode']]}{line[15:65]}"
        f"{phot}{line[71]}{row.get('ref', ''):>5}{line[77:]}"
    )
