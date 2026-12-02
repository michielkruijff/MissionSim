"""Time, ephemeris and coordinate transformations.

Ported from: BEADUTIL.pas (JD2000, GetInertialState, FindOrbitPars, GetBulge, GetLVLH),
CootUnit.pas (COOT20 sidereal angle), SolLunaUnit.pas (SOLUNA), PR2000Unit.pas,
RESTglobalvars.pas (transformcoor / inversetransformcoor), tetherVisib.pas (sun/shadow test).

Inertial frame = mean geocentric equatorial of date (the frame of SOLUNA / COOT20).
"""
import math
from datetime import datetime, timezone

from .consts import (MU, RE, RPOLE, E2, STD20, OMT20, OMQ20, RAD, TWOPI, ECL, R_SUN, OMEGA_E)
from .vec import add, sub, scale, dot, cross, norm, unit

_EPOCH0 = datetime(2000, 1, 1, tzinfo=timezone.utc)


# ----------------------------------------------------------------- time
def parse_epoch(s):
    if isinstance(s, datetime):
        d = s
    else:
        d = datetime.fromisoformat(str(s).replace("Z", "+00:00"))
    if d.tzinfo is None:
        d = d.replace(tzinfo=timezone.utc)
    return d.astimezone(timezone.utc)


def mjd2000(d):
    """Days since 2000-01-01 00:00 UTC (the 'MJD2000' of COOT20 / SOLUNA)."""
    return (d - _EPOCH0).total_seconds() / 86400.0


def jd2000_legacy(year, month, day, hour, minute, sec):
    """Direct port of BEADUTIL.JD2000 (valid 1901-2099). Kept for regression against mjd2000()."""
    jj = int((14 - month) / 12)
    l = year - 1900 * int(year / 1900) - jj
    jd1950 = day - 18234 + int((1461 * l) / 4) + int((367 * (month - 2 + jj * 12)) / 12)
    jd1950 += ((hour * 60 + minute) * 60 + sec) / 86400.0
    return jd1950 - 18262


def gmst(day):
    """Greenwich sidereal angle [rad], COOT20 formula, day = MJD2000."""
    return ((STD20 + OMT20 * day + OMQ20 * day * day) * RAD) % TWOPI


# ----------------------------------------------------------------- ephemeris
def soluna(day):
    """Port of ESA SOLUNA: analytical Sun & Moon position [m], mean equatorial frame of date.
    Sun ~0.01 deg, Moon <0.1 deg. Returns (r_moon, r_sun)."""
    cecl, secl = math.cos(ECL), math.sin(ECL)
    D = day - 0.5
    X7 = (0.779072 + 0.273790931e-2 * D) * TWOPI
    X8 = (0.993126 + 0.27377785e-2 * D) * TWOPI
    X1 = (0.606434 + 0.3660110129e-1 * D) * TWOPI
    X2 = (0.374897 + 0.3629164709e-1 * D) * TWOPI
    X3 = (0.259091 + 0.367481952e-1 * D) * TWOPI
    X4 = X1 - X7
    S8, S2, S3, S4 = math.sin(X8), math.sin(X2), math.sin(X3), math.sin(X4)
    C8, C2, C3, C4 = math.cos(X8), math.cos(X2), math.cos(X3), math.cos(X4)
    ST2 = 2 * S2 * C2; CT2 = C2 * C2 - S2 * S2
    ST4 = 2 * S4 * C4; CT4 = C4 * C4 - S4 * S4
    SM24 = S2 * CT4 - C2 * ST4
    CM24 = C2 * CT4 + S2 * ST4
    # Sun
    ASs = X7 + S8 * (335e-4 + 698e-6 * C8)
    RSOL = 0.1496190e9 - 0.2505768e7 * C8
    RY = RSOL * math.sin(ASs)
    sun = (RSOL * math.cos(ASs) * 1e3, cecl * RY * 1e3, secl * RY * 1e3)
    # Moon
    AL = (X1 + 0.1097618 * S2 - 0.02223356 * SM24 + 0.01149008 * ST4
          + 0.003728217 * ST2 - 0.003238555 * S8 - 0.003994865 * S3 * C3
          - 0.001027805 * (ST2 * CT4 - CT2 * ST4)
          - 0.0009987162 * (SM24 * C8 + CM24 * S8) + 0.0009308423 * (S2 * CT4 + C2 * ST4)
          + 0.0007999426 * (ST4 * C8 - CT4 * S8) - 0.001250819 * S8 * C2
          - 0.0006060171 * S4)
    BL = 0.08950145 * S3 - 0.003025237 * (S3 * CT4 - C3 * ST4) + (0.009744755 * S2 - 0.001774418 * SM24) * C3
    RLUN = (0.3850038e6 - 0.2090411e5 * C2 - 0.3698941e4 * CM24 - 0.2956716e4 * CT4 - 0.5679099e3 * CT2
            + 0.2465153e3 * (CT2 * CT4 + ST2 * ST4) - 0.2064605e3 * (CT4 * C8 + ST4 * S8)
            - 0.15044e3 * (C2 * (C8 + CT4) + S2 * (S8 - ST4) + CM24 * C8 - SM24 * S8))
    RBL = RLUN * math.cos(BL)
    RY = RBL * math.sin(AL)
    RZ = RLUN * math.sin(BL)
    moon = (RBL * math.cos(AL) * 1e3, (cecl * RY - secl * RZ) * 1e3, (secl * RY + cecl * RZ) * 1e3)
    return moon, sun


def precession_matrix(day):
    """Port of PR2000: r(mean-of-date) = P * r(J2000). day = MJD2000 (converted to Julian centuries
    from J2000.0 here; the Pascal original passed days straight into the century polynomial)."""
    T = (day - 0.5) / 36525.0
    asec = math.pi / 180 / 3600
    GZ = (2306.2181 * T + 0.30188 * T * T + 0.017998 * T ** 3) * asec
    ZA = (2306.2181 * T + 1.09468 * T * T + 0.018203 * T ** 3) * asec
    TH = (2004.3109 * T - 0.42665 * T * T + 0.041833 * T ** 3) * asec
    CGZ, SGZ, CZA, SZA, CTH, STH = math.cos(GZ), math.sin(GZ), math.cos(ZA), math.sin(ZA), math.cos(TH), math.sin(TH)
    return ((CGZ * CZA * CTH - SGZ * SZA, -SGZ * CZA * CTH - CGZ * SZA, -CZA * STH),
            (CGZ * SZA * CTH + SGZ * CZA, -SGZ * SZA * CTH + CGZ * CZA, -SZA * STH),
            (CGZ * STH, -SGZ * STH, CTH))


def eclipse(r, sun):
    """Shadow state from apparent Sun/Earth discs (conical umbra/penumbra).
    Same angle test as tetherVisib.pas (SunA1 < SunA2), extended with the solar disc size.
    Returns (state, illumination): state 0 = sunlit, 1 = penumbra, 2 = umbra."""
    rs = sub(sun, r)
    d_s = norm(rs)
    d_e = norm(r)
    th_s = math.asin(min(1.0, R_SUN / d_s))
    th_e = math.asin(min(1.0, RE / d_e))
    c = -dot(r, rs) / (d_e * d_s)
    gam = math.acos(max(-1.0, min(1.0, c)))   # angle Sun centre - Earth centre seen from s/c
    if gam >= th_e + th_s:
        return 0, 1.0
    if gam <= th_e - th_s:
        return 2, 0.0
    # partial: overlap of two discs
    a, b = th_s, th_e
    x = (gam * gam + a * a - b * b) / (2 * gam)
    y2 = max(0.0, a * a - x * x)
    y = math.sqrt(y2)
    area = (a * a * math.acos(max(-1, min(1, x / a))) + b * b * math.acos(max(-1, min(1, (gam - x) / b))) - gam * y)
    return 1, max(0.0, min(1.0, 1.0 - area / (math.pi * a * a)))


# ----------------------------------------------------------------- orbital elements
def kepler_to_cart(a, e, inc, raan, argp, nu, mu=MU):
    """Port of BEADUTIL.GetInertialState (Theta, o, BIGO, i, e, a)."""
    H = math.sqrt(mu * a * (1 - e * e))
    R = a * (1 - e * e) / (1 + e * math.cos(nu))
    co, so = math.cos(argp), math.sin(argp)
    cO, sO = math.cos(raan), math.sin(raan)
    ci, si = math.cos(inc), math.sin(inc)
    l1 = co * cO - so * sO * ci
    m1 = co * sO + so * cO * ci
    n1 = so * si
    l2 = -so * cO - co * sO * ci
    m2 = -so * sO + co * cO * ci
    n2 = co * si
    ksi = R * math.cos(nu)
    eta = R * math.sin(nu)
    r = (l1 * ksi + l2 * eta, m1 * ksi + m2 * eta, n1 * ksi + n2 * eta)
    k = mu / H
    v = (k * (-l1 * math.sin(nu) + l2 * (e + math.cos(nu))),
         k * (-m1 * math.sin(nu) + m2 * (e + math.cos(nu))),
         k * (-n1 * math.sin(nu) + n2 * (e + math.cos(nu))))
    return r, v


def cart_to_kepler(r, v, mu=MU):
    """Osculating elements (a, e, i, RAAN, argp, nu, u). Replaces BEADUTIL.FindOrbitPars with the
    standard vector formulation (same outputs; circular / equatorial cases handled like the original:
    argp := 0 for e < 1e-4, RAAN := 0 for i ~ 0). u = argument of latitude."""
    rm = norm(r)
    v2 = dot(v, v)
    h = cross(r, v)
    hm = norm(h)
    a = 1.0 / (2.0 / rm - v2 / mu)
    ev = sub(scale(cross(v, h), 1.0 / mu), scale(r, 1.0 / rm))
    e = norm(ev)
    inc = math.acos(max(-1.0, min(1.0, h[2] / hm)))
    n = (-h[1], h[0], 0.0)
    nm = norm(n)
    if nm < 1e-10 * hm:
        raan = 0.0
        n = (1.0, 0.0, 0.0); nm = 1.0
    else:
        raan = math.atan2(n[1], n[0]) % TWOPI
    # argument of latitude
    u = math.atan2(dot(r, cross(h, n)) / hm, dot(r, n)) % TWOPI
    if e < 1e-4:
        argp = 0.0
        nu = u
    else:
        argp = math.atan2(dot(ev, cross(h, n)) / hm, dot(ev, n)) % TWOPI
        nu = (u - argp) % TWOPI
    return a, e, inc, raan, argp, nu, u


def lvlh_matrix(r, v):
    """LVLH (orbit) frame as matrix LVLH->inertial. x ~ velocity, z = nadir, y = -orbit normal.
    (GetLVLH in BEADUTIL.pas used v1 = horizontal, v2 = radial out, v3 = v1 x v2.)"""
    z = scale(unit(r), -1.0)
    y = scale(unit(cross(r, v)), -1.0)
    x = cross(y, z)
    return ((x[0], y[0], z[0]), (x[1], y[1], z[1]), (x[2], y[2], z[2]))


# ----------------------------------------------------------------- Earth-fixed / geodetic
def eci_to_ecef(r, theta):
    c, s = math.cos(theta), math.sin(theta)
    return (c * r[0] + s * r[1], -s * r[0] + c * r[1], r[2])


def ecef_to_eci(r, theta):
    c, s = math.cos(theta), math.sin(theta)
    return (c * r[0] - s * r[1], s * r[0] + c * r[1], r[2])


def ecef_to_geodetic(p):
    """Returns (lat, lon, h) geodetic, WGS84. Iterative, like BEADUTIL.GEOC2GEOD but in closed loop on h."""
    x, y, z = p
    lon = math.atan2(y, x)
    rho = math.hypot(x, y)
    lat = math.atan2(z, rho * (1 - E2))
    h = 0.0
    for _ in range(6):
        sl = math.sin(lat)
        N = RE / math.sqrt(1 - E2 * sl * sl)
        if abs(math.cos(lat)) > 1e-9:
            h = rho / math.cos(lat) - N
        else:
            h = abs(z) - RPOLE
        lat = math.atan2(z, rho * (1 - E2 * N / (N + h)))
    return lat, lon, h


def geodetic_to_ecef(lat, lon, h):
    sl, cl = math.sin(lat), math.cos(lat)
    N = RE / math.sqrt(1 - E2 * sl * sl)
    return ((N + h) * cl * math.cos(lon), (N + h) * cl * math.sin(lon), (N * (1 - E2) + h) * sl)


def get_bulge(geoclat):
    """Port of BEADUTIL.GetBulge: Earth radius change [m] vs equator (negative, -21.3 km at the pole) as function of geocentric latitude [rad]
    ('simple flattening model', polynomial fit; error ~100 m). altitude ~ |r| - RE + bulge."""
    g = abs(geoclat)
    return -78.9788 * g ** 4 + 12436.6405 * g ** 3 - 28922.8584 * g * g + 1486.573 * g


def altitude_simple(r):
    """Fast altitude using the YESSIM bulge polynomial."""
    rm = norm(r)
    return rm - RE - get_bulge(math.asin(max(-1.0, min(1.0, r[2] / rm))))  # MTBMain: Altitude - BulgeEffect


def ray_ellipsoid(origin_ecef, dir_ecef):
    """First intersection of a ray with the WGS84 ellipsoid. Returns (point, distance) or (None, None)."""
    k = RE / RPOLE
    o = (origin_ecef[0], origin_ecef[1], origin_ecef[2] * k)
    d = (dir_ecef[0], dir_ecef[1], dir_ecef[2] * k)
    A = dot(d, d)
    B = 2 * dot(o, d)
    C = dot(o, o) - RE * RE
    disc = B * B - 4 * A * C
    if disc < 0:
        return None, None
    t = (-B - math.sqrt(disc)) / (2 * A)
    if t < 0:
        return None, None
    p = add(origin_ecef, scale(dir_ecef, t))
    return p, t * norm(dir_ecef)


def state_from_geographic(lat, lon, alt, speed, azimuth, fpa, theta, earth_relative=False):
    """Initial inertial state from geodetic lat/lon/alt + velocity magnitude, azimuth (from North, clockwise)
    and flight-path angle (above local horizontal). Role of RESTglobalvars.transformcoor (which took
    inclination + North flag instead of azimuth). All angles rad."""
    p = geodetic_to_ecef(lat, lon, alt)
    sl, cl, so, co = math.sin(lat), math.cos(lat), math.sin(lon), math.cos(lon)
    east = (-so, co, 0.0)
    north = (-sl * co, -sl * so, cl)
    up = (cl * co, cl * so, sl)
    ve = speed * math.cos(fpa) * math.sin(azimuth)
    vn = speed * math.cos(fpa) * math.cos(azimuth)
    vu = speed * math.sin(fpa)
    v = add(add(scale(east, ve), scale(north, vn)), scale(up, vu))
    r_i = ecef_to_eci(p, theta)
    v_i = ecef_to_eci(v, theta)
    if earth_relative:
        v_i = add(v_i, cross((0.0, 0.0, OMEGA_E), r_i))
    return r_i, v_i


def geographic_from_state(r, v, theta):
    """Inverse (role of inversetransformcoor): lat, lon, alt, inertial speed, azimuth, flight-path angle."""
    p = eci_to_ecef(r, theta)
    lat, lon, h = ecef_to_geodetic(p)
    vf = eci_to_ecef(v, theta)
    sl, cl, so, co = math.sin(lat), math.cos(lat), math.sin(lon), math.cos(lon)
    ve = -so * vf[0] + co * vf[1]
    vn = -sl * co * vf[0] - sl * so * vf[1] + cl * vf[2]
    vu = cl * co * vf[0] + cl * so * vf[1] + sl * vf[2]
    sp = norm(v)
    return lat, lon, h, sp, math.atan2(ve, vn) % TWOPI, math.asin(max(-1, min(1, vu / sp)))


def state_from_tle(line1, line2, epoch_dt):
    """TLE -> state at epoch via SGP4 (TEME frame, treated as mean-of-date: < 0.01 deg difference)."""
    from sgp4.api import Satrec, jday
    sat = Satrec.twoline2rv(line1.strip(), line2.strip())
    jd, fr = jday(epoch_dt.year, epoch_dt.month, epoch_dt.day, epoch_dt.hour, epoch_dt.minute,
                  epoch_dt.second + epoch_dt.microsecond * 1e-6)
    err, r, v = sat.sgp4(jd, fr)
    if err != 0:
        raise ValueError(f"SGP4 error code {err} for the given TLE at the simulation epoch")
    return tuple(x * 1e3 for x in r), tuple(x * 1e3 for x in v)
