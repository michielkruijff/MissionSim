"""Geomagnetic field along the track.

YESSIM / ETBSIM called IGRF through MagField.dll (igrf, geigeo, Geopack; 32-bit Windows Fortran,
coefficients of the early 2000s). Here: IGRF-14 via the pure-Python package ppigrf, evaluated for
all output samples in one vectorised call after the run (secular variation within a run is ignored).
"""
import math


def igrf_track(epoch, lat_deg, lon_deg, alt_km):
    """Returns lists (B_east, B_north, B_up) in nT in the local geodetic frame."""
    import numpy as np
    import ppigrf
    be, bn, bu = ppigrf.igrf(np.asarray(lon_deg, float), np.asarray(lat_deg, float), np.asarray(alt_km, float),
                             epoch.replace(tzinfo=None))
    return [float(v) for v in np.ravel(be)], [float(v) for v in np.ravel(bn)], [float(v) for v in np.ravel(bu)]


def enu_to_ecef(be, bn, bu, lat_deg, lon_deg):
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    sl, cl, so, co = math.sin(la), math.cos(la), math.sin(lo), math.cos(lo)
    return (-so * be - sl * co * bn + cl * co * bu,
            co * be - sl * so * bn + cl * so * bu,
            cl * bn + sl * bu)
