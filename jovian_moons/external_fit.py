"""Fit one external Jovian candidate to its complete, deduplicated astrometry."""
import math
from pathlib import Path

import numpy as np
from astropy.time import Time

from .dynamics import EPOCH_COMMON_JD, JupDynamics, classify_group
from .integration import AU_KM, GM_JUP
from .linkage import Linker
from .mpc import parse_mpc80_lines, split_oppositions
from .photometry import estimate_H_V

# Additional ground sites in the external-candidate arcs (j17E09a and S229424).
# MPC https://minorplanetcenter.net/iau/lists/ObsCodes.html: east longitude
# (degrees), rho cos(phi') and rho sin(phi') in equatorial Earth radii.
_EXTRA_STATIONS = {
    "309": dict(name="Cerro Paranal", lon_deg=289.59569, rcos=0.909943, rsin=-0.414336),
    "675": dict(name="Palomar Mountain", lon_deg=243.13746, rcos=0.836357, rsin=0.546831),
    "X11": dict(name="VLT Survey Telescope, Paranal", lon_deg=289.59604, rcos=0.909953, rsin=-0.414324),
}


def _check_geometry(name, dyn, obs):
    for o in obs:
        if o["stn"] not in dyn.obscodes:
            raise ValueError(f"{name}: unknown MPC observatory {o['stn']!r}")
        if not (0 <= o["ra"] < 360 and -90 <= o["dec"] <= 90):
            raise ValueError(f"{name}: invalid sky coordinates")

    # The outer planet vectors end earlier than Jupiter's. Leave room at the
    # start for light time (even 8 AU takes less than 0.05 day); the linkage
    # integrator stops exactly at each emission time.
    vectors = (dyn.sp_jup, dyn.sp_ear, dyn.sp_sun, dyn.sp_sat, dyn.sp_ura, dyn.sp_nep)
    lo = max(v.x[0] for v in vectors)
    hi = min(v.x[-1] for v in vectors)
    start, end = Time([obs[0]["mjd"], obs[-1]["mjd"]], format="mjd", scale="utc").tdb.jd
    if not lo <= EPOCH_COMMON_JD <= hi:
        raise ValueError(f"{name}: 2025 catalog epoch outside ephemeris")
    if start - 0.05 < lo or end > hi:
        first, last = Time([lo + 0.05, hi], format="jd", scale="tdb").utc.iso
        raise ValueError(f"{name}: arc outside ephemeris ({first} to {last} UTC)")


def fit_candidate(
    name: str, lines: list[str], *, previous: dict | None = None,
    seed: list[float] | None = None, h_v: float | None = None, vectors: Path | None = None,
) -> dict:
    """Return master-catalog fit fields for one candidate or raise ValueError.

    Input rows must be measured MPC80 positions under one designation. An
    explicit Jupiter-relative ICRF seed (AU, AU/day at 2025-01-01 TDB) takes
    precedence over a prior catalog state. Neither replaces fitting the data.
    """
    if any(len(line) != 80 or line[14] in "Ss" or line[72:77].lower() == "synth" for line in lines):
        raise ValueError(f"{name}: expected measured ground-based MPC80 positions")
    arcs = parse_mpc80_lines(lines)
    if len(arcs) != 1:
        raise ValueError(f"{name}: missing MPC80 input or mixed designations")
    (obs,) = arcs.values()
    if len(obs) != len(lines) or len({(o["mjd"], o["stn"]) for o in obs}) != len(lines):
        raise ValueError(f"{name}: malformed MPC80 input or duplicate station/time")
    seasons = split_oppositions(obs)
    if len(seasons) < 2 or len(obs) < 4:
        raise ValueError(f"{name}: need at least four positions over two oppositions (>120 day gap)")

    try:
        dyn = JupDynamics(vec_npz=vectors)
    except KeyError as exc:
        raise ValueError(f"{name}: incomplete ephemeris: {exc}") from exc
    dyn.obscodes.update(_EXTRA_STATIONS)
    _check_geometry(name, dyn, obs)
    previous = previous or {}
    if h_v is None:
        h_v = estimate_H_V(dyn, obs)
    if h_v is None:
        h_v = previous.get("H_V")
    if h_v is None or not math.isfinite(h_v) or h_v <= 0:
        raise ValueError(f"{name}: need usable photometry or a positive finite H_V")
    h_v = round(h_v, 2)
    diameter = round(1329 / math.sqrt(0.04) * 10 ** (-h_v / 5), 2)
    if diameter <= 0:
        raise ValueError(f"{name}: H_V implies a zero catalog diameter")

    linker = Linker(dyn, seasons)
    if seed is None:
        seed = previous.get("state_icrf_au_au_day")
        if seed is not None and previous.get("epoch_jdtdb") != EPOCH_COMMON_JD:
            raise ValueError(f"{name}: prior state is not at the 2025 catalog epoch")
    if seed is None:
        fit = linker.fit()
    else:
        state = np.asarray(seed, dtype=float)
        if state.shape != (6,) or not np.isfinite(state).all():
            raise ValueError(f"{name}: expected a finite six-component ICRF seed")
        radius = math.hypot(*state[:3])
        if not (71492 / AU_KM < radius <= 0.4 and math.hypot(*state[3:]) < math.sqrt(2 * GM_JUP / radius)):
            raise ValueError(f"{name}: expected a bound Jovian seed in AU and AU/day")
        # finish() skips the blind search's line-of-sight guard. The tangent
        # projection alone cannot distinguish an observation from its antipode.
        if np.any(np.linalg.norm(linker.center - linker.dist[:, None] * linker.los, axis=1) > 0.4):
            raise ValueError(f"{name}: observations outside Jupiter's Hill sphere")
        fit = linker.finish(EPOCH_COMMON_JD, state)
    # Both paths terminate in Linker.finish: full rank, bound, no clipping,
    # 2-D RMS <= 1 arcsec and maximum residual <= 3 arcsec on the entire arc.
    if fit is None:
        raise ValueError(f"{name}: no acceptable bound fit to all positions (RMS <= 1″, peak <= 3″)")

    el = fit["elements"]
    # Catalog assignments can be curated using long-term means (e.g. EMv29
    # and EMv44). Never infer Ananke subgroups from osculating inclination.
    group = previous.get("group") or classify_group(el["a_mkm"], el["e"], el["i_deg"], name)
    return dict(
        group=group, subgroup=previous.get("subgroup"), epoch_jdtdb=fit["t0_jd"],
        n_obs=len(obs), n_opp=len(seasons), arc_days=round(obs[-1]["mjd"] - obs[0]["mjd"], 1),
        date_start=Time(obs[0]["mjd"], format="mjd").iso[:10],
        date_end=Time(obs[-1]["mjd"], format="mjd").iso[:10],
        rms_2d_arcsec=round(fit["rms_2d"], 4), max_res_arcsec=round(fit["max_res"], 4),
        H_V=h_v, diameter_km=diameter, diameter_src="albedo_0.04",
        state_icrf_au_au_day=fit["y_fit"].tolist(),
        **{k: el[k] for k in ("a_mkm", "e", "i_deg", "om_deg", "w_deg", "M_deg", "q_mkm", "Q_mkm", "P_days")},
    )
