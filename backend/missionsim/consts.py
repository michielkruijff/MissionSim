"""Constants. SI units (m, s, kg, rad) unless stated.

Origin: CootUnit.pas (ESA COOT20) - values modernised to WGS84/EGM96 where the
2005 code used older figures (XMU = 398601.3 km3/s2, FFLAT = 1/298.257).
"""
import math

PI = math.pi
TWOPI = 2.0 * math.pi
RAD = math.pi / 180.0
DEG = 180.0 / math.pi

MU = 3.986004418e14          # Earth GM [m3/s2]
RE = 6378137.0               # equatorial radius WGS84 [m]  (CootUnit RE)
FLAT = 1.0 / 298.257223563   # flattening
RPOLE = RE * (1.0 - FLAT)
E2 = FLAT * (2.0 - FLAT)     # CootUnit FLATSQ
J2 = 1.08262668e-3           # HighOrderAcceleration.pas used 1082.645e-6
J3 = -2.5327e-6              # (-2.546e-6 in HighOrderAcceleration.pas)
J4 = -1.6196e-6              # (-1.649e-6 in HighOrderAcceleration.pas)

MU_SUN = 1.32712440018e20    # COOT20 XMUS = 132715.0e6 km3/s2
MU_MOON = MU / 81.30056      # COOT20 XMUM = XMU/81.301
AU = 1.495978707e11
R_SUN = 6.957e8
SOLAR_CONST = 1361.0         # W/m2 at 1 AU

G0 = 9.80665
KB = 1.380649e-23
NA = 6.02214076e23
RGAS = 8.314462618           # J/mol/K
QE = 1.602176634e-19         # Beadvars.pas ElectronCharge
C_LIGHT = 299792458.0        # CootUnit CLIGHT

D_AVG = 3.65e-10             # mean collision diameter [m] (RESTglobalvars.pas d_avg)

# --- COOT20: Greenwich sidereal angle  W = STD20 + OMT20*DAY + OMQ20*DAY^2  [deg], DAY in MJD2000
_AN = ((360 + 41) * 60 + 50.54841) / 240.0
_BN = 8640184.812866 / (36525 * 240.0)
OMQ20 = 0.093104 / (240.0 * 36525.0 ** 2)
STD20 = _AN - (_BN - OMQ20 * 0.5) * 0.5
OMT20 = _BN - OMQ20 + 360.0
OMEGA_E = OMT20 * RAD / 86400.0   # COOT20 OMROT [rad/s]
ECL = RAD * 23.439291             # obliquity of the ecliptic at J2000
