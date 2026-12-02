"""Gravity: central body, zonal harmonics J2..J4, Sun & Moon third body.

J2 form as in MTBMain.pas (J2Factor / J2XYFactor / J2ZFactor) and J2eqm.for.
J3/J4 replace HighOrderAcceleration.pas (whose Legendre loop overwrote instead of summed
dU/dphi, and whose tesseral terms were zeroed) with closed-form zonal accelerations.
"""
import math
from .consts import MU, RE, J2, J3, J4, MU_SUN, MU_MOON


def accel_earth(r, degree=2):
    x, y, z = r
    r2 = x * x + y * y + z * z
    rm = math.sqrt(r2)
    k = -MU / (r2 * rm)
    ax, ay, az = k * x, k * y, k * z
    if degree >= 2:
        s2 = z * z / r2
        f = 1.5 * J2 * RE * RE / r2          # J2Factor
        fxy = 1.0 - 5.0 * s2                 # J2XYFactor
        ax += k * x * f * fxy
        ay += k * y * f * fxy
        az += k * z * f * (fxy + 2.0)        # J2ZFactor
    if degree >= 3:
        r7 = r2 * r2 * r2 * rm
        c3 = -2.5 * J3 * MU * RE ** 3 / r7
        zz = z * z
        ax += c3 * x * (3 * z - 7 * z * zz / r2)
        ay += c3 * y * (3 * z - 7 * z * zz / r2)
        az += c3 * (6 * zz - 7 * zz * zz / r2 - 0.6 * r2)
    if degree >= 4:
        r7 = r2 * r2 * r2 * rm
        c4 = 1.875 * J4 * MU * RE ** 4 / r7
        s2 = z * z / r2
        ax += c4 * x * (1 - 14 * s2 + 21 * s2 * s2)
        ay += c4 * y * (1 - 14 * s2 + 21 * s2 * s2)
        az += c4 * z * (5 - 70.0 / 3.0 * s2 + 21 * s2 * s2)
    return ax, ay, az


def accel_third(r, rb, mu_b):
    dx, dy, dz = rb[0] - r[0], rb[1] - r[1], rb[2] - r[2]
    d3 = (dx * dx + dy * dy + dz * dz) ** 1.5
    b3 = (rb[0] * rb[0] + rb[1] * rb[1] + rb[2] * rb[2]) ** 1.5
    return (mu_b * (dx / d3 - rb[0] / b3), mu_b * (dy / d3 - rb[1] / b3), mu_b * (dz / d3 - rb[2] / b3))


def accel_sun_moon(r, sun, moon, use_sun, use_moon):
    ax = ay = az = 0.0
    if use_sun:
        a = accel_third(r, sun, MU_SUN); ax += a[0]; ay += a[1]; az += a[2]
    if use_moon:
        a = accel_third(r, moon, MU_MOON); ax += a[0]; ay += a[1]; az += a[2]
    return ax, ay, az
