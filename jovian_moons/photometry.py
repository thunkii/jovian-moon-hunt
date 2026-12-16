"""Photometry and absolute magnitude (H_V) estimation using IAU H-G phase law."""
import math
import numpy as np

# Approximate solar-color band transformations to Johnson V
BAND_TO_V = {
    "V": 0.0, "v": 0.0,
    "R": 0.4, "r": 0.4,
    "G": 0.1, "g": -0.3,
    "w": 0.1, "C": 0.2,
    "i": 0.6, "": 0.2,
}


def estimate_H_V(dyn, obs_list, G=0.15):
    """Estimate median V-band absolute magnitude H_V from MPC observations using the H-G phase curve."""
    Hs = []
    for o in obs_list:
        if o.get("mag") is None:
            continue
        ro, jt = dyn.obs_ssb_pos(o["mjd"], o.get("stn", "568"))
        rj = dyn.sp_jup(jt)
        rs = dyn.sp_sun(jt)
        r_hel = float(np.linalg.norm(rj - rs))
        delta = float(np.linalg.norm(rj - ro))
        cos_a = float(np.clip(np.dot(rj - rs, rj - ro) / (r_hel * delta), -1.0, 1.0))
        alpha = math.acos(cos_a)
        phi1 = math.exp(-3.33 * (math.tan(0.5 * alpha) ** 0.63))
        phi2 = math.exp(-1.87 * (math.tan(0.5 * alpha) ** 1.22))
        phase_mag = -2.5 * math.log10((1.0 - G) * phi1 + G * phi2)
        v_mag = o["mag"] + BAND_TO_V.get(o.get("band", ""), 0.2)
        Hs.append(v_mag - 5.0 * math.log10(r_hel * delta) - phase_mag)
    return float(np.median(Hs)) if Hs else None
