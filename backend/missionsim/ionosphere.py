"""Ionosphere (electron density) models.

ETBSIM used the IRI model through IRI.dll (iris13, 32-bit Windows Fortran build) or a
time table of electron density along the orbit (Beadinit.pas). Ported / provided here:
  iri      - International Reference Ionosphere via PyIRI (pure-Python IRI, NRL; CCIR foF2 maps,
             hmF2, layer thicknesses; driven by F10.7). Evaluated along the track after the run.
  none     - 0
  chapman  - simple alpha-Chapman F2 layer with day/night and F10.7 scaling (stand-in for IRI)
  table    - the ETBSIM orbit time table (linear interpolation, repeating)
"""
import math

MODELS = ("iri", "chapman", "table", "none")

# ETBSIM Beadinit.pas default table (time [s], Ne [m-3]) - as evidently intended (the Pascal
# source reused index 8 for the last rows).
ETB_TABLE = ((0, 1e12), (1800, 2e12), (3000, 1e11), (4200, 1e11), (5700, 1.2e12), (6300, 1.1e12),
             (7500, 1.9e12), (7800, 1.25e12), (8100, 2.2e12), (9000, 1e11), (9900, 1e11), (12000, 1e12))


class Ionosphere:
    def __init__(self, cfg, f107=150.0):
        self.model = str(cfg.get("model", "iri")).lower()
        if self.model not in MODELS:
            raise ValueError(f"ionosphere.model must be one of {MODELS}")
        self.warning = None
        self.use_iri = self.model == "iri"
        if self.use_iri:
            try:
                import PyIRI  # noqa: F401
            except Exception as ex:  # pragma: no cover
                self.use_iri = False
                self.warning = f"PyIRI not available ({ex}); ionosphere fell back to the Chapman layer"
            self.model = "chapman"      # in-loop value; replaced by the IRI track after the run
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


def iri_track(epoch, t, lat_deg, lon_deg, alt_km, f107, ut_step_h=0.25):
    """IRI electron density along a trajectory (PyIRI).

    One PyIRI call per calendar day gives the layer parameters (NmF2, hmF2, thicknesses, F1, E) on
    a 15-minute UT grid for all sample positions of that day; they are interpolated linearly to the
    sample times and the profile is evaluated at each sample altitude.
    Returns lists (ne [m-3], NmF2 [m-3], hmF2 [km])."""
    import os
    from datetime import timedelta
    import numpy as np
    import PyIRI
    import PyIRI.main_library as ml
    coeff = os.path.join(os.path.dirname(PyIRI.__file__), "coefficients")
    n = len(t)
    ne = np.full(n, np.nan); nm = np.full(n, np.nan); hm = np.full(n, np.nan)
    when = [epoch + timedelta(seconds=float(x)) for x in t]
    days = {}
    for i, w in enumerate(when):
        days.setdefault((w.year, w.month, w.day), []).append(i)
    lat = np.asarray(lat_deg, float); lon = np.asarray(lon_deg, float); alt = np.asarray(alt_km, float)
    aut = np.arange(0.0, 24.0 - 1e-9, ut_step_h)      # PyIRI accepts 0 <= UT < 24
    for (y, m, d), idx in days.items():
        idx = np.asarray(idx)
        ut = np.array([when[i].hour + when[i].minute / 60.0 + when[i].second / 3600.0 for i in idx])
        F2, F1, E, _Es, _sun, _mag, _edp = ml.IRI_density_1day(y, m, d, aut, lon[idx], lat[idx],
                                                              np.array([300.0]), float(f107), coeff, 0)
        k0 = np.minimum((ut / ut_step_h).astype(int), len(aut) - 2)
        w1 = np.minimum(ut / ut_step_h - k0, 1.0)   # last 15 min of the day: hold the 23:45 value
        g = np.arange(len(idx))
        keys = ((F2, "Nm"), (F1, "Nm"), (E, "Nm"), (F2, "hm"), (F1, "hm"), (E, "hm"), (F2, "B_bot"),
                (F2, "B_top"), (F1, "B_bot"), (E, "B_bot"), (E, "B_top"))
        x = np.empty((11, 1, len(idx)))
        for r, (dct, key) in enumerate(keys):
            a = np.nan_to_num(np.asarray(dct[key], float))
            x[r, 0, :] = a[k0, g] * (1 - w1) + a[k0 + 1, g] * w1
        for c0 in range(0, len(idx), 64):          # profile builder returns [1, N_V, N_G]: take the diagonal
            sl = slice(c0, c0 + 64)
            edp = ml.EDP_builder(x[:, :, sl], alt[idx][sl])
            m_ = edp.shape[1]
            ne[idx[sl]] = edp[0, np.arange(m_), np.arange(m_)]
        nm[idx] = x[0, 0, :]
        hm[idx] = x[3, 0, :]
    clean = lambda a: [None if v != v else float(v) for v in a]
    return clean(ne), clean(nm), clean(hm)
