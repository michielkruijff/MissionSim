"""Ionosphere (electron density) models.

ETBSIM used the IRI model through IRI.dll (iris13, Fortran, no source in the archive) or a
time table of electron density along the orbit (Beadinit.pas). Ported / provided here:
  none     - 0
  chapman  - simple alpha-Chapman F2 layer with day/night and F10.7 scaling (stand-in for IRI)
  table    - the ETBSIM orbit time table (linear interpolation, repeating)
"""
import math

MODELS = ("none", "chapman", "table")

# ETBSIM Beadinit.pas default table (time [s], Ne [m-3]) - as evidently intended (the Pascal
# source reused index 8 for the last rows).
ETB_TABLE = ((0, 1e12), (1800, 2e12), (3000, 1e11), (4200, 1e11), (5700, 1.2e12), (6300, 1.1e12),
             (7500, 1.9e12), (7800, 1.25e12), (8100, 2.2e12), (9000, 1e11), (9900, 1e11), (12000, 1e12))


class Ionosphere:
    def __init__(self, cfg, f107=150.0):
        self.model = str(cfg.get("model", "chapman")).lower()
        if self.model not in MODELS:
            raise ValueError(f"ionosphere.model must be one of {MODELS}")
        self.f107 = float(cfg.get("f107", f107))
        self.nmf2_day = float(cfg.get("nmf2_day", 0.0)) or 4.0e11 * (1.0 + 0.012 * (self.f107 - 70.0))
        self.night_frac = float(cfg.get("night_fraction", 0.2))
        self.hmf2 = float(cfg.get("hmf2_km", 300.0)) * 1e3
        self.H = float(cfg.get("scale_height_km", 60.0)) * 1e3
        tab = cfg.get("table") or ETB_TABLE
        self.table = [(float(a), float(b)) for a, b in tab]

    def __call__(self, alt, cos_sza, t):
        """Electron density [m-3]. cos_sza = cosine of the solar zenith angle at the sub-satellite point."""
        if self.model == "none":
            return 0.0
        if self.model == "table":
            tab = self.table
            tt = t % tab[-1][0]
            for k in range(1, len(tab)):
                if tt <= tab[k][0]:
                    t0, n0 = tab[k - 1]; t1, n1 = tab[k]
                    return n0 + (n1 - n0) * (tt - t0) / (t1 - t0)
            return tab[-1][1]
        day = max(0.0, cos_sza) ** 0.5
        nm = self.nmf2_day * (self.night_frac + (1 - self.night_frac) * day)
        hm = self.hmf2 + 50e3 * (1 - day)
        z = (alt - hm) / self.H
        z = max(-8.0, z)
        return nm * math.exp(0.5 * (1 - z - math.exp(-z)))
