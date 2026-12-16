"""Portable path configuration for jovian-moon-hunt."""
import os
from pathlib import Path

REPO_ROOT = Path(os.environ.get("JOVIAN_HUNT_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = REPO_ROOT / "data"
ASTROMETRY_DIR = DATA_DIR / "astrometry"
ORBITS_DIR = DATA_DIR / "orbits"
EPHEMERIS_DIR = DATA_DIR / "ephemeris"
WORK_DIR = Path(os.environ.get("JOVIAN_HUNT_WORK", REPO_ROOT / "work"))
VIZ_DIR = REPO_ROOT / "viz"
