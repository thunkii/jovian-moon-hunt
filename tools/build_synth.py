#!/usr/bin/env python3
"""Build the portable make_synth.pyz with the standard library only."""
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parents[1]
FILES = (
    "LICENSE", "tools/make_synth.py", "data/ephemeris/vec0126_ssb.npz", "data/orbits/mpc_obscodes.json",
    *(f"jovian_moons/{module}.py" for module in
      ("__init__", "config", "dynamics", "integration", "linkage", "mpc", "photometry")),
)

# Numba needs source files on disk for its cache. Keep imports and data local
# to this invocation, even if another version of the repo is installed.
BOOT = """import os, runpy, sys, tempfile, zipfile
from pathlib import Path

with tempfile.TemporaryDirectory() as tmp:
    with zipfile.ZipFile(sys.argv[0]) as archive:
        archive.extractall(tmp)
    os.environ['JOVIAN_HUNT_ROOT'] = tmp
    runpy.run_path(str(Path(tmp) / 'tools/make_synth.py'), run_name='__main__')
"""


def build(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(path, "w", compression=ZIP_DEFLATED) as archive:
        archive.writestr("__main__.py", BOOT)
        for name in FILES:
            archive.write(ROOT / name, name)


if __name__ == "__main__":
    output = ROOT / "work/make_synth.pyz"
    build(output)
    print(output)
