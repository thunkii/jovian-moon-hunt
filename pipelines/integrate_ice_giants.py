#!/usr/bin/env python3
"""Refresh Uranus and Neptune candidate means from tracked 2025 osculating elements.

Optional dependency for this offline step only: rebound==4.4.11. The atlas builder
reads the saved means without importing REBOUND. See REPLICATION.md.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SYSTEM = ROOT / "data/ephemeris/outer_system_2025.json"
ORBITS = ROOT / "data/orbits/outer_extra_moons.json"
AU_KM = 149597870.7
YEARS = 100_000
SAMPLES_PER_YEAR = 3
EPSILON = 1e-9
OBLIQUITY = math.radians(23.4392911)


def simulation(system, planet, candidates):
    import rebound

    sim = rebound.Simulation()
    sim.G = 86400**2 / AU_KM**3
    sim.integrator = "ias15"
    sim.ri_ias15.epsilon = EPSILON
    sim.dt = 3.0
    bodies = system["bodies"]
    for body in bodies:
        x, y, z = body["pos"]
        vx, vy, vz = body["vel"]
        sim.add(m=body["gm"], x=x, y=y, z=z, vx=vx, vy=vy, vz=vz)
    sim.N_active = len(bodies)
    names = [body["name"] for body in bodies]
    host = names.index(planet.title())
    # The 2025 orbits are relative to the system barycenter, J2000 ecliptic.
    rotation = rebound.Rotation(angle=OBLIQUITY, axis="x")
    for moon in candidates:
        el = moon["epoch_2025"]
        if not (el["a_mkm"] > 0 and 0 <= el["e"] < 1 and 0 <= el["i_deg"] <= 180):
            raise ValueError(f"Invalid 2025 orbit: {moon['name']}")
        primary = sim.particles[host]
        # Construct relative to a stationary host, then rotate and translate.
        orbit = rebound.Particle(simulation=sim, primary=rebound.Particle(m=primary.m),
                                 a=el["a_mkm"] * 1e6 / AU_KM, e=el["e"],
                                 inc=math.radians(el["i_deg"]), Omega=math.radians(el["om_deg"]),
                                 omega=math.radians(el["w_deg"]), M=math.radians(el["M_deg"]))
        orbit.rotate(rotation)
        orbit.xyz = np.add(orbit.xyz, primary.xyz)
        orbit.vxyz = np.add(orbit.vxyz, primary.vxyz)
        sim.add(orbit)
    return sim, host, names.index("Sun+Inner")


def elements(r, v, host, sun, first, mu):
    """One chunk, axes (time, body, coordinate). Osculating elements in Gm, degrees, days."""
    def norm(x):
        return np.linalg.norm(x, axis=-1)

    pole = np.cross(r[:, host] - r[:, sun], v[:, host] - v[:, sun])
    pole /= norm(pole)[:, None]
    dr = r[:, first:] - r[:, host, None]
    dv = v[:, first:] - v[:, host, None]
    h = np.cross(dr, dv)
    a = 1 / (2 / norm(dr) - norm(dv)**2 / mu)
    e = norm(np.cross(dv, h) / mu - dr / norm(dr)[..., None])
    if not np.all((a > 0) & (e < 1)):
        raise ValueError("Unbound or invalid orbit; no means written")
    h /= norm(h)[..., None]
    ecliptic = [0, -math.sin(OBLIQUITY), math.cos(OBLIQUITY)]
    i_ecl = np.rad2deg(np.arccos(np.clip(h @ ecliptic, -1, 1)))
    i_porb = np.rad2deg(np.arccos(np.clip(np.sum(h * pole[:, None], axis=-1), -1, 1)))
    period = 2 * np.pi * np.sqrt(a**3 / mu)
    samples = np.stack([a * AU_KM / 1e6, e, i_ecl, i_porb, period], axis=-1)
    if not np.isfinite(samples).all():
        raise ValueError("Non-finite elements; no means written")
    return samples


def integrate(system, planet, candidates, years=YEARS, samples_per_year=SAMPLES_PER_YEAR):
    sim, host, sun = simulation(system, planet, candidates)
    mu = sim.G * sim.particles[host].m
    step = 365.25 / samples_per_year
    count = years * samples_per_year
    # Keep memory bounded even for long runs. The output cadence is not the IAS15 step.
    r = np.empty((min(count, 4096), sim.N, 3))
    v = np.empty_like(r)
    total = np.zeros((len(candidates), 5))
    low = np.full_like(total, np.inf)
    high = np.full_like(total, -np.inf)
    for start in range(0, count, len(r)):
        size = min(len(r), count - start)
        for j in range(size):
            if start + j:
                sim.integrate((start + j) * step)
            sim.serialize_particle_data(xyz=r[j], vxvyvz=v[j])
        block = elements(r[:size], v[:size], host, sun, sim.N_active, mu)
        total += block.sum(axis=0)
        low = np.minimum(low, block.min(axis=0))
        high = np.maximum(high, block.max(axis=0))
    for idx, moon in enumerate(candidates):
        mean = {"bound": True, "n_samples": count}
        for stat, values in (("mean", total / count), ("min", low), ("max", high)):
            a, e, i, porb, period = values[idx].tolist()
            mean.update({f"a_{stat}_mkm": a, f"e_{stat}": e, f"i_ecl_{stat}_deg": i,
                         f"i_porb_{stat}_deg": porb})
            if stat == "mean":
                mean["P_mean_days"] = period
        moon["mean"] = mean


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ORBITS)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    system = json.loads(SYSTEM.read_text(encoding="utf-8"))
    if data["epoch_jdtdb"] != system["epoch_jdtdb"] or system["epoch_jdtdb"] != 2460676.5:
        raise ValueError("Expected 2025-01-01 TDB for both the planets and satellite states")
    for planet in ("uranus", "neptune"):
        refit_key = f"{planet}_refits"
        has_any = False
        if data[planet]:
            print(f"{planet.title()}: {len(data[planet])} candidates, {YEARS:,} years")
            integrate(system, planet, data[planet])
            has_any = True
        if data.get(refit_key):
            print(f"{planet.title()} refits: {len(data[refit_key])} published moon(s), {YEARS:,} years")
            integrate(system, planet, data[refit_key])
            has_any = True
        if has_any:
            data["integration"][planet] = dict(
                span_years=YEARS, sample_days=365.25 / SAMPLES_PER_YEAR,
                integrator="REBOUND IAS15", epsilon=EPSILON,
            )
        else:
            data["integration"].pop(planet, None)
    args.output.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
