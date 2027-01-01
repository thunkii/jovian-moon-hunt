"""MPC 80-column astrometry parsing, formatting, and opposition grouping."""
from collections import defaultdict
from datetime import date, timedelta
from math import floor
from pathlib import Path
from astropy.time import Time


def parse_mpc80_file(path):
    """Parse an MPC 80-column optical astrometry file into {designation: [obs_dict, ...]}.

    Uses strict fixed-column slicing so discovery flags (`*`) and note flags in columns
    12-15 (e.g. `JMRD253*5C`, `JMRD253 KC`) are handled without splitting errors.
    """
    with open(Path(path), "r", encoding="utf-8", errors="replace") as f:
        return parse_mpc80_lines(f)


def parse_mpc80_lines(lines):
    """Parse optical observations from an iterable, skipping unparseable lines as for files."""
    obs = defaultdict(list)
    for ln in lines:
        if len(ln) < 79:
            continue
        des = ln[0:12].strip().rstrip("*").strip()
        if not des or des.startswith("#"):
            continue
        try:
            yr = int(ln[15:19])
            mo = int(ln[20:22])
            day = float(ln[23:32])
            rh = int(ln[32:34])
            rm = int(ln[35:37])
            rs = float(ln[38:44])
            dsgn = -1.0 if ln[44] == "-" else 1.0
            dd = int(ln[45:47])
            dm = int(ln[48:50])
            ds = float(ln[51:56])
        except Exception:
            continue
        iday = int(day)
        fday = day - iday
        mjd = Time(f"{yr:04d}-{mo:02d}-{iday:02d}T00:00:00", format="isot", scale="utc").mjd + fday
        ra = 15.0 * (rh + rm / 60.0 + rs / 3600.0)
        dec = dsgn * (dd + dm / 60.0 + ds / 3600.0)
        mag_s = ln[65:70].strip()
        band = ln[70:71].strip()
        mag = float(mag_s) if mag_s else None
        stn = ln[77:80].strip()
        obs[des].append({
            "mjd": float(mjd),
            "ra": float(ra),
            "dec": float(dec),
            "mag": mag,
            "band": band,
            "stn": stn,
            "note": ln[12:15],
        })
    for des in obs:
        obs[des].sort(key=lambda o: o["mjd"])
    return dict(obs)


def format_mpc80_line(desig, mjd_utc, ra_deg, dec_deg, mag=None, band="R", stn="T14", cat="V", note=" ",
                      *, discovery=False, survey_precision=False):
    """Format a single optical observation as a standard MPC 80-column record."""
    # The original Subaru deliverable used 5 decimal days, 0.01s RA and
    # 0.1 arcsec Dec, padded on the right to the same fixed-column widths.
    precision = 5 if survey_precision else 6
    fraction = mjd_utc - floor(mjd_utc)
    day = date(1858, 11, 17) + timedelta(days=floor(mjd_utc))
    if round(fraction, precision) == 1:
        day += timedelta(days=1)
        fraction = 0
    day_val = day.day + fraction

    ra_h = (ra_deg % 360.0) / 15.0
    rh = int(ra_h)
    rm = int((ra_h - rh) * 60.0)
    rs = (ra_h - rh - rm / 60.0) * 3600.0
    if rs >= (59.995 if survey_precision else 59.9995):
        rs = 0.0
        rm += 1
        if rm >= 60:
            rm = 0
            rh = (rh + 1) % 24

    dsgn = "-" if dec_deg < 0 else "+"
    ad = abs(dec_deg)
    dd = int(ad)
    dm = int((ad - dd) * 60.0)
    ds = (ad - dd - dm / 60.0) * 3600.0
    if ds >= (59.95 if survey_precision else 59.995):
        ds = 0.0
        dm += 1
        if dm >= 60:
            dm = 0
            dd += 1

    des_col = f"{desig:>12s}"[:12]
    mag_col = f"{mag:5.1f}{band:1s}" if mag is not None else "      "
    disc = "*" if discovery else " "
    day_str = f"{day_val:08.5f} " if survey_precision else f"{day_val:09.6f}"
    ra_sec = f"{rs:05.2f} " if survey_precision else f"{rs:06.3f}"
    dec_sec = f"{ds:04.1f} " if survey_precision else f"{ds:05.2f}"
    line = (
        f"{des_col}{disc}{note[0]}C"
        f"{day:%Y %m} {day_str}"
        f"{rh:02d} {rm:02d} {ra_sec}"
        f"{dsgn}{dd:02d} {dm:02d} {dec_sec}"
        f"         {mag_col}{cat:1s}     {stn:>3s}"
    )
    return line


def split_oppositions(obs_list, gap_days=120.0):
    """Group sorted observations into distinct oppositions separated by > gap_days."""
    arr = sorted(obs_list, key=lambda o: o["mjd"])
    if not arr:
        return []
    grps = [[arr[0]]]
    for o in arr[1:]:
        if o["mjd"] - grps[-1][-1]["mjd"] > gap_days:
            grps.append([o])
        else:
            grps[-1].append(o)
    return grps
