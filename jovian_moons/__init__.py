"""Core package for archival Jovian irregular moon searching, recovery, and N-body orbit fitting."""
from .config import REPO_ROOT, DATA_DIR, ASTROMETRY_DIR, ORBITS_DIR, EPHEMERIS_DIR, WORK_DIR, VIZ_DIR
from .mpc import parse_mpc80_file, format_mpc80_line, split_oppositions
from .dynamics import JupDynamics, classify_group, EPOCH_COMMON_JD
from .photometry import estimate_H_V

__all__ = [
    "REPO_ROOT",
    "DATA_DIR",
    "ASTROMETRY_DIR",
    "ORBITS_DIR",
    "EPHEMERIS_DIR",
    "WORK_DIR",
    "VIZ_DIR",
    "parse_mpc80_file",
    "format_mpc80_line",
    "split_oppositions",
    "JupDynamics",
    "classify_group",
    "EPOCH_COMMON_JD",
    "estimate_H_V",
]
