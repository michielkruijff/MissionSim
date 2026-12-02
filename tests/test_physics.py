"""Regression / sanity tests. Run from the repo root:  python -m pytest tests"""
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "backend"))

from missionsim import frames as F
from missionsim.consts import MU, RE, J2, J3, J4, AU
from missionsim.gravity import accel_earth
from missionsim.atmosphere import sarho, atst81, Atmosphere
from missionsim.aero import fm_coeffs
from missionsim.sim import simulate

QUIET = {"models": {"gravity_degree": 0, "sun": False, "moon": False},
         "atmosphere": {"model": "exponential", "rho0": 0.0}, "thruster": {"mode": "none"},
         "attitude": {"dynamics": False}}


def test_time_matches_legacy_jd2000():
    d = datetime(2026, 12, 2, 13, 5, 7, tzinfo=timezone.utc)
    assert abs(F.mjd2000(d) - F.jd2000_legacy(2026, 12, 2, 13, 5, 7)) < 1e-9
    assert abs(math.degrees(F.gmst(0.5)) - 280.4606) < 1e-3      # GMST at J2000.0


def test_sun_moon_distances():
    moon, sun = F.soluna(9832.5)
    assert 0.98 < F.norm(sun) / AU < 1.02
    assert 3.5e8 < F.norm(moon) < 4.1e8


def test_gravity_is_gradient_of_potential():
    def U(p):
        x, y, z = p
        r = math.sqrt(x * x + y * y + z * z); s = z / r
        return MU / r * (1 - J2 * (RE / r) ** 2 * .5 * (3 * s * s - 1) - J3 * (RE / r) ** 3 * .5 * (5 * s ** 3 - 3 * s)
                         - J4 * (RE / r) ** 4 * (35 * s ** 4 - 30 * s * s + 3) / 8)
    p = (4.1e6, 3.3e6, 4.0e6)
    a = accel_earth(p, 4)
    for i in range(3):
        hi = tuple(p[j] + (1.0 if j == i else 0) for j in range(3))
        lo = tuple(p[j] - (1.0 if j == i else 0) for j in range(3))
        assert abs((U(hi) - U(lo)) / 2 - a[i]) < 1e-7


def test_kepler_roundtrip_and_geodetic():
    r, v = F.kepler_to_cart(6628e3, 0.01, math.radians(51.6), 1.0, 2.0, 0.5)
    a, e, i, O, w, nu, u = F.cart_to_kepler(r, v)
    assert abs(a - 6628e3) < 1e-3 and abs(e - 0.01) < 1e-9 and abs(math.degrees(i) - 51.6) < 1e-9
    assert abs(O - 1.0) < 1e-9 and abs(w - 2.0) < 1e-7 and abs(nu - 0.5) < 1e-7
    for lat in (0, 30, 60, 89):
        p = F.geodetic_to_ecef(math.radians(lat), 0.3, 250e3)
        assert abs(F.ecef_to_geodetic(p)[2] - 250e3) < 1e-3
        assert abs(F.altitude_simple(p) - 250e3) < 150       # YESSIM bulge polynomial: ~100 m


def test_atmosphere_models_agree_roughly():
    for h in (150e3, 200e3, 300e3):
        ref = sarho(h)
        assert 0.4 < atst81(h)[2] / ref < 2.5
        rho, T, M = Atmosphere({"model": "nrlmsis"})(h, 0.3, 0.1, datetime(2027, 3, 20, 12))
        assert 0.3 < rho / ref < 3.0 and 500 < T < 1500 and 14 < M < 29


def test_free_molecular_flat_plate():
    cp, cf = fm_coeffs(8.0, 8.0, 0.0, 0.3)      # plate normal to hypersonic flow
    assert 2.0 < cp < 2.3 and cf == 0.0
    cp, cf = fm_coeffs(-8.0, 8.0, 0.0, 0.3)     # leeward
    assert abs(cp) < 1e-6


def test_two_body_energy_conserved():
    out = simulate({**QUIET, "duration_s": 20000, "dt_s": 10})
    sma = out["satellites"][0]["columns"]["sma_km"]
    assert abs(sma[-1] - sma[0]) < 1e-3


def test_j2_nodal_regression():
    cfg = {**QUIET, "models": {"gravity_degree": 2, "sun": False, "moon": False}, "duration_s": 86400, "dt_s": 10,
           "output_dt_s": 60, "initial": {"kepler": {"alt_perigee_km": 400, "alt_apogee_km": 400, "inc_deg": 51.6}}}
    c = simulate(cfg)["satellites"][0]["columns"]
    a = RE + 400e3
    expect = -1.5 * J2 * (RE / a) ** 2 * math.sqrt(MU / a ** 3) * math.cos(math.radians(51.6)) * 86400 * 180 / math.pi
    assert abs((c["raan_deg"][-1] - c["raan_deg"][0]) - expect) < 0.02


def test_default_run_drag_compensation_and_pointing():
    out = simulate({"duration_s": 5400})
    s = out["satellites"][0]["summary"]
    assert s["status"] == "completed"
    assert abs(s["mean_thrust_mN"] - s["mean_drag_mN"]) < 0.02 * s["mean_drag_mN"]
    assert s["max_nadir_error_deg"] < 0.5
    assert 0.2 < s["eclipse_fraction"] < 0.45


def test_drag_decay_and_constellation():
    out = simulate({"duration_s": 20000, "dt_s": 10, "attitude": {"dynamics": False}, "thruster": {"control_law": "off"},
                    "initial": {"kepler": {"alt_perigee_km": 200, "alt_apogee_km": 200}},
                    "constellation": {"count": 3, "planes": 3, "raan_spread_deg": 360}})
    assert len(out["satellites"]) == 3
    assert out["satellites"][0]["summary"]["mean_sma_change_km"] < -0.5
    raans = [s["columns"]["raan_deg"][0] for s in out["satellites"]]
    assert abs((raans[1] - raans[0]) % 360 - 120) < 1e-6


def test_iri_and_igrf_along_track():
    out = simulate({"duration_s": 5400})
    assert not out["warnings"]
    c = out["satellites"][0]["columns"]
    assert all(v is not None and 1e9 < v < 1e13 for v in c["ne_m3"])
    assert all(200 < v < 500 for v in c["hmf2_km"])
    assert all(18000 < v < 65000 for v in c["b_total_nT"])          # 250 km: ~22-57 uT
    # nadir pointing: body z is down, so B_body_z ~ -B_up
    assert all(abs(z + u) < 0.01 * b for z, u, b in zip(c["b_body_z_nT"], c["b_up_nT"], c["b_total_nT"]))


def test_wind_increases_sideslip():
    base = {"duration_s": 1500, "thruster": {"control_law": "off"}}
    a = simulate(base)["satellites"][0]["columns"]["sideslip_deg"]
    b = simulate({**base, "atmosphere": {"wind_east_m_s": 300}})["satellites"][0]["columns"]["sideslip_deg"]
    assert max(map(abs, b)) > max(map(abs, a)) + 0.5
