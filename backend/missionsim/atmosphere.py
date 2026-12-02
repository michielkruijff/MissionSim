"""Neutral atmosphere models.

Ported from RESTglobalvars.pas / BEADUTIL.pas:
  exponential  - 'Simple'  : rho0 * exp(-h/H)
  refatm       - 'RefAtm'  : SARHO, piecewise fit (US Std Atm < 118 km; exospheric-temperature fit above)
  gost         - 'GOST'    : ATST81 below 150 km, RussianSARho above
  nrlmsis      - 'MSIS'    : the original called gtd7_ in Atmosphere.dll (MSISE Fortran). Here: pymsis
                             (NRLMSIS 2.x / MSISE-00), same inputs F10.7, F10.7a, Ap.
Each model returns (rho [kg/m3], T [K], M [kg/kmol]).
The HWM93 wind model (gws5_ in Atmosphere.dll) is not ported; a constant horizontal wind
(wind_east_m_s, wind_north_m_s, relative to the co-rotating atmosphere) can be set instead.
"""
import math

MODELS = ("exponential", "refatm", "gost", "nrlmsis")


def _power(x, y):
    return 1.0 if x <= 0 else math.exp(math.log(x) * y)


def sa_temp(km, lat_deg, exos_temp):
    """Port of SATemp (RESTglobalvars.pas): simple temperature profile [K]."""
    if km > 300:
        return exos_temp
    if km > 93:
        return 190 + (km - 93) / (300 - 93) * (exos_temp - 190)
    if km > 80:
        return 190.0
    if km > 52:
        return 270 + (km - 52) / (80 - 52) * (190 - 270)
    if km > 48:
        return 270.0
    if km > 32:
        return 228 + (km - 32) / (48 - 32) * (270 - 228)
    if km > 20:
        return 217 + (km - 20) / (32 - 20) * (228 - 217)
    top = 17 - abs(lat_deg / 10)
    if km > top:
        return 217.0
    return 288 + km / top * (217 - 288)


def sarho(alt, exos_temp=1000.0):
    """Port of SARHO / RHO: errors <0.2% to 36 km; <6% to 120 km; else <25% to 1000 km."""
    km = alt / 1000.0
    if km > 220:
        x = (1 + 2.9 * (km - 200) / exos_temp) ** 2
        return 1.47e-16 * exos_temp * (3000 - exos_temp) / (x * x * x * x * x) + 0.032 / (km + 1200.0) ** 4
    if km > 180:
        r1 = 1 / ((km - 95) ** 3 * 2600)
        x = (1 + 2.9 * (km - 200) / exos_temp) ** 2
        r2 = 1.47e-16 * exos_temp * (3000 - exos_temp) / (x ** 5)
        return r1 + (r2 - r1) * (km - 180) / 40
    if km > 118:
        return 1.0 / ((km - 95.0) ** 3 * 2600.0)
    if km > 87:
        return 1.0e8 * _power(1.0 + km / 31.58, -23)
    if km > 52:
        return 0.10219 * _power(1.0 + km / -156.59, 12)
    if km > 48:
        return 0.62434 * math.exp(km / -7.8162)
    if km > 32:
        return 14.045 * _power(1.0 + km / 36.38, -11)
    if km > 20:
        return 2.6206 * _power(1.0 + km / 191.14, -34)
    if km > 11:
        return 2.0487 * math.exp(km / -6.374)
    return 1.2250 * _power(1.0 + km / -44.8, 4.3)


def russian_sarho(alt):
    """Port of RussianSARho (used above 150 km in GOST mode)."""
    A = (0.2173e-9, 0.486e-11)
    H = (150000.0, 300000.0)
    K1 = (0.3734e-4, 0.1547e-4)
    K2 = (0.8004e-10, 0.7111e-11)
    i = 1 if alt >= 300000 else 0
    return (A[i] * math.exp(-K1[i] * (alt - H[i]) + K2[i] * (alt - H[i]) ** 2)) * 9.80665


# ---- ATST81 tables (GOST 4401-81 standard atmosphere), ported verbatim
_HS1 = (-2000, 0, 11000, 20000, 32000, 47000, 51000, 71000, 85000, 94000, 102450, 117777)
_BET1 = (-0.0065, -0.0065, 0, 0.0010, 0.0028, 0, -0.0028, -0.0020, 0, 0, 0, 0)
_BET2 = (-0.0065, -0.0065, 0, 0.0010, 0.0028, 0, -0.0028, -0.0020, 0, 0.0030, 0.0110, 0)
_TS1 = (301.15, 288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65, 186.65, 186.525, 203.81, 334.417)
_TS2 = (301.15, 288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65, 186.65, 186.65, 212.00, 380.60)
_DAVLS = (1.27774e+5, 1.01325e+5, 2.26320e+4, 5.47487e+3, 8.68014e+2, 1.10906e+2, 6.69384e+1, 3.95639e+0,
          3.63406586e-1, 6.9984585e-2, 1.641364679e-2, 2.66618e-3)
_HC = (120000, 140000, 160000, 200000, 250000, 325000, 400000, 600000, 800000, 1200000)
_BET3 = (0.011259, 0.006800, 0.003970, 0.001750, 0.000570, 0.0001500, 0.0000200, 0.0000005, 0, 0)
_TS3 = (334.42, 559.60, 695.60, 854.40, 941.90, 984.65, 995.90, 999.90, 1000, 1000)
_HS2 = (120000, 150000, 200000, 250000, 350000, 450000, 600000, 800000, 1000000)
_M = (17, 16, 15, 15, 14, 13, 12, 12, 11)
_A = ((0.25878381e+4, -0.70569099e-1, 0.72521969e-6, -0.33255478e-11, 0.57369403e-17),
      (0.10163937e+4, -0.2119530830e-1, 0.1671627815e-6, -0.5894237068e-12, 0.7826684089e-18),
      (0.7631575e+3, -0.1150600844e-1, 0.6612598428e-7, -0.1708736137e-12, 0.1669823114e-18),
      (0.1882203e+3, -0.2265999519e-2, 0.1041726141e-7, -0.2155574922e-13, 0.1687430962e-19),
      (0.2804823e+3, -0.2432231125e-2, 0.8055024663e-8, -0.1202418519e-13, 0.6805101379e-20),
      (0.5599362e+3, -0.3714141392e-2, 0.9358870345e-8, -0.1058591881e-13, 0.4525531532e-20),
      (0.8358756e+3, -0.4265393073e-2, 0.8252842085e-8, -0.7150127437e-14, 0.2335744331e-20),
      (0.836996e+2, -0.3162492458e-3, 0.4602064246e-9, -0.3021858469e-15, 0.7512304301e-22),
      (0.383220e+2, -0.50980e-4, 0.18100e-10, 0.0, 0.0))
_HM = (120000, 250000, 400000, 650000, 900000, 1050000)
_B = ((46.9083, -29.71210e-5, 12.08693e-10, -1.85675e-15),
      (40.4668, -15.52722e-5, 3.55735e-10, -3.02340e-16),
      (6.3770, 6.25497e-5, -1.10144e-10, 3.36907e-17),
      (75.6896, -17.61243e-5, 1.33603e-10, -2.87884e-17),
      (112.4838, -30.68086e-5, 2.90329e-10, -9.20616e-17),
      (9.8970, -1.19732e-5, 7.78247e-12, -1.77541e-18))


def _idx(tab, x):
    i = 0
    for j, t in enumerate(tab):
        if x - t < 0:
            break
        i = j
    return i


def atst81(h):
    """Port of ATST81 (GOST standard atmosphere). h [m] -> (T [K], p [Pa], rho [kg/m3], M [kg/kmol])."""
    Rz, Rud, Rgas, g0, AML, AVO = 6356767.0, 287.05287, 8314.32, 9.80665, 28.964420, 602.257e24
    h = min(max(h, -2000.0), 1200000.0)
    Hgp = Rz * h / (Rz + h)
    if h > 120000:
        i = _idx(_HC, h)
        T = _TS3[i] + _BET3[i] * (h - _HC[i])
        j = _idx(_HM, h)
        b = _B[j]
        amol = ((b[3] * h + b[2]) * h + b[1]) * h + b[0]
    else:
        i = _idx(_HS1, Hgp)
        T = (_TS1[i] + _BET1[i] * (Hgp - _HS1[i])) if h < 94000 else (_TS2[i] + _BET2[i] * (Hgp - _HS1[i]))
        if h <= 94000:
            amol = AML
        elif h < 97500:
            amol = 28.82 + 0.158 * math.sqrt(1 - 0.000000075 * (h - 94000) ** 2) - 0.0002479 * math.sqrt(97500 - h)
        else:
            amol = 28.85 - 0.0001511 * (h - 97500)
        T = T * amol / AML
    if h < 120000:
        if abs(_BET2[i]) <= 0.0001:
            p = _DAVLS[i] * math.exp(math.log(10) * 0.434294 * g0 * (_HS1[i] - Hgp) / (Rud * T))
        else:
            p = _DAVLS[i] * math.exp(math.log((_TS2[i] + _BET2[i] * (Hgp - _HS1[i])) / _TS2[i]) * (-g0 / (_BET2[i] * Rud)))
    else:
        k = _idx(_HS2, h)
        a = _A[k]
        akon = ((((a[4] * h + a[3]) * h + a[2]) * h + a[1]) * h + a[0]) * 10.0 ** _M[k]
        p = akon * Rgas * T / AVO
    rho = p * amol / (Rgas * T)
    return T, p, rho, amol


def mean_molar_mass(alt):
    """Mean molar mass [kg/kmol] vs altitude, from the ATST81 tables."""
    return atst81(alt)[3]


class Atmosphere:
    """Callable density model: atm(alt_m, lat_rad, lon_rad, datetime) -> (rho, T, M)."""

    def __init__(self, cfg):
        self.model = str(cfg.get("model", "nrlmsis")).lower()
        if self.model not in MODELS:
            raise ValueError(f"atmosphere.model must be one of {MODELS}")
        self.scale = float(cfg.get("density_scale", 1.0))
        self.rho0 = float(cfg.get("rho0", 1.225))
        self.H = float(cfg.get("scale_height_m", 7200.0))
        self.exos = float(cfg.get("exospheric_temp_K", 1000.0))
        self.f107 = float(cfg.get("f107", 150.0))
        self.f107a = float(cfg.get("f107a", 150.0))
        self.ap = float(cfg.get("ap", 4.0))
        self.msis_version = cfg.get("msis_version", 2.1)
        self.wind_e = float(cfg.get("wind_east_m_s", 0.0))
        self.wind_n = float(cfg.get("wind_north_m_s", 0.0))
        self.warning = None
        self._pymsis = None
        if self.model == "nrlmsis":
            try:
                import numpy as np
                import pymsis
                self._pymsis = pymsis
                self._np = np
            except Exception as ex:  # pragma: no cover
                self.model = "refatm"
                self.warning = f"pymsis not available ({ex}); fell back to 'refatm'"

    def __call__(self, alt, lat, lon, when):
        m = self.model
        if m == "exponential":
            rho = self.rho0 * math.exp(-alt / self.H)
            T = sa_temp(alt / 1000, math.degrees(lat), self.exos)
            M = mean_molar_mass(alt)
        elif m == "refatm":
            rho = sarho(alt, self.exos)
            T = sa_temp(alt / 1000, math.degrees(lat), self.exos)
            M = mean_molar_mass(alt)
        elif m == "gost":
            T, _p, rho, M = atst81(alt)
            if alt >= 150000:
                rho = russian_sarho(alt)
        else:
            np = self._np
            out = self._pymsis.calculate(np.datetime64(when.replace(tzinfo=None)), math.degrees(lon),
                                         math.degrees(lat), alt / 1000.0, self.f107, self.f107a,
                                         [[self.ap] * 7], version=self.msis_version)
            o = out.reshape(-1)
            rho = float(o[0])
            T = float(o[10])
            ntot = 0.0
            for k in (1, 2, 3, 4, 5, 6, 7, 8, 9):
                v = float(o[k])
                if v == v:
                    ntot += v
            M = rho / ntot * 6.02214076e26 if ntot > 0 else mean_molar_mass(alt)
        return rho * self.scale, T, M
