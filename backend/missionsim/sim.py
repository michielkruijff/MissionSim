"""Mission simulator main loop: box-shaped smallsat in (V)LEO with drag, electric propulsion,
attitude dynamics & control, power, camera and ground-station coverage.

Integrator: fixed-step RK4 on [r, v, q, w, m] (the Newtonian integration of YESSIM's BEADSTAR /
MiticoRkn, without the tether beads). The environment (density, Sun/Moon, shadow, thrust command,
attitude target) is evaluated once per step; gravity, aerodynamics, control and rigid-body
dynamics (Euler equations as in MiticoDerivative.pas) are evaluated in every RK stage.
"""
import math
import random
from datetime import timedelta

from . import frames as F
from .consts import (MU, RE, OMEGA_E, AU, SOLAR_CONST, G0, C_LIGHT, RAD, DEG, TWOPI)
from .vec import (add, sub, scale, dot, cross, norm, unit, qmul, qconj, qnorm, qmat, mv, mtv, mmul, mT,
                  quat_from_mat, quat_from_rotvec, rotvec_from_quat, euler321_from_mat,
                  quat_from_euler321, triad, axis)
from .gravity import accel_earth, accel_sun_moon
from .atmosphere import Atmosphere
from .ionosphere import Ionosphere, iri_track
from .magnetic import igrf_track, enu_to_ecef
from .aero import box_panels, aero_force_torque, projected_area, knudsen, fm_weight
from .propulsion import Thruster

MAX_STEPS = 600_000          # total integration steps over all satellites (server protection)
REENTRY_ALT = 90e3           # stop when below [m]

ATT_LAWS = ("none", "nadir", "ram", "max_power", "inertial")


# ------------------------------------------------------------------ defaults
def default_config():
    return {
        "epoch": "2027-03-20T12:00:00Z",
        "duration_s": 11000.0,
        "dt_s": 1.0,
        "output_dt_s": 20.0,
        "seed": 1,
        "models": {"gravity_degree": 2, "sun": True, "moon": True, "gravity_gradient": True,
                   "magnetic_field": True},
        "atmosphere": {"model": "nrlmsis", "f107": 150.0, "f107a": 150.0, "ap": 4.0, "density_scale": 1.0,
                       "exospheric_temp_K": 1000.0, "rho0": 1.225, "scale_height_m": 7200.0,
                       "wind_east_m_s": 0.0, "wind_north_m_s": 0.0},
        "ionosphere": {"model": "iri"},
        "spacecraft": {
            "mass_kg": 30.0, "propellant_kg": 1.0,
            "box_m": [0.6, 0.25, 0.25], "com_offset_m": [0.03, 0.0, 0.0], "inertia_kgm2": None,
            "wall_temp_K": 300.0, "sigma_n": 1.0, "sigma_t": 1.0,
            "kn_continuum": 0.01, "kn_free_molecular": 10.0,
            "panels": [
                {"enabled": True, "normal": "-z", "width_m": 0.25, "length_m": 0.6, "mount": "deployed",
                 "sun_tracking": False, "shaft": "y", "side": 1, "efficiency": 0.29},
                {"enabled": True, "normal": "-z", "width_m": 0.25, "length_m": 0.6, "mount": "deployed",
                 "sun_tracking": False, "shaft": "y", "side": -1, "efficiency": 0.29},
            ],
            "battery_Wh": 80.0, "bus_load_W": 15.0,
        },
        "attitude": {"dynamics": True, "law": "nadir", "max_torque_Nm": [2e-3, 2e-3, 2e-3],
                     "determination_accuracy_deg": 0.05, "bandwidth_rad_s": 0.05, "damping": 1.0,
                     "initial_offset_deg": [0.0, 0.0, 0.0], "initial_rates_deg_s": [0.0, 0.0, 0.0]},
        "thruster": {"mode": "conventional", "control_law": "drag_compensation", "axis": "+x",
                     "thrust_N": 0.005, "isp_s": 1500.0, "efficiency": 0.45,
                     "collection_efficiency": 0.4, "intake_area_m2": 0.0, "ion_molar_mass": 131.293,
                     "period_s": 600.0, "duty_cycle": 0.5, "arc_deg": 60.0, "power_limited": False,
                     "cathode": {"model": "hollow", "voltage_drop_V": 20.0, "keeper_power_W": 5.0,
                                 "feac_a": 1e-9, "feac_b": 600.0, "feac_tips": 10000}},
        "camera": {"fov_deg": [2.0, 2.0], "pixels": [4096, 4096], "shutter_s": 0.0005},
        "constellation": {"count": 1, "planes": 1, "raan_spread_deg": 0.0, "phase_spread_deg": 360.0,
                          "walker_f": 0, "altitude_offset_km": [0.0, 0.0]},
        "initial": {
            "type": "kepler",
            "kepler": {"alt_perigee_km": 250.0, "alt_apogee_km": 250.0, "inc_deg": 96.5, "raan_deg": 30.0,
                       "argp_deg": 0.0, "nu_deg": 0.0},
            "cartesian": {"r_km": [6628.137, 0.0, 0.0], "v_km_s": [0.0, -0.878, 7.705]},
            "tle": {"line1": "", "line2": ""},
            "geographic": {"lat_deg": 0.0, "lon_deg": 0.0, "alt_km": 250.0, "speed_m_s": 7755.0,
                           "azimuth_deg": 350.0, "flight_path_deg": 0.0, "earth_relative": False},
        },
        "ground_stations": [
            {"name": "Svalbard", "lat_deg": 78.23, "lon_deg": 15.39, "alt_m": 450.0, "min_elevation_deg": 5.0},
            {"name": "Kiruna", "lat_deg": 67.86, "lon_deg": 20.96, "alt_m": 400.0, "min_elevation_deg": 5.0},
            {"name": "Noordwijk", "lat_deg": 52.22, "lon_deg": 4.42, "alt_m": 0.0, "min_elevation_deg": 5.0},
        ],
        "comms": {"frequency_MHz": 2245.0},
    }


def merge(base, over):
    """Recursive dict merge (lists replaced)."""
    out = dict(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        elif v is not None or k in ("inertia_kgm2",):
            out[k] = v
    return out


# ------------------------------------------------------------------ initial conditions
def initial_state(cfg, epoch, theta0):
    ini = cfg["initial"]
    typ = str(ini.get("type", "kepler")).lower()
    if typ == "kepler":
        k = ini["kepler"]
        if "sma_km" in k and k.get("sma_km"):
            a = float(k["sma_km"]) * 1e3
            e = float(k.get("ecc", 0.0))
        else:
            rp = RE + float(k["alt_perigee_km"]) * 1e3
            ra = RE + float(k["alt_apogee_km"]) * 1e3
            if ra < rp:
                rp, ra = ra, rp
            a = 0.5 * (rp + ra)
            e = (ra - rp) / (ra + rp)
        return F.kepler_to_cart(a, e, float(k["inc_deg"]) * RAD, float(k["raan_deg"]) * RAD,
                                float(k["argp_deg"]) * RAD, float(k["nu_deg"]) * RAD)
    if typ == "cartesian":
        c = ini["cartesian"]
        return tuple(float(x) * 1e3 for x in c["r_km"]), tuple(float(x) * 1e3 for x in c["v_km_s"])
    if typ == "tle":
        t = ini["tle"]
        if not t.get("line1") or not t.get("line2"):
            raise ValueError("initial.tle needs line1 and line2")
        return F.state_from_tle(t["line1"], t["line2"], epoch)
    if typ == "geographic":
        g = ini["geographic"]
        return F.state_from_geographic(float(g["lat_deg"]) * RAD, float(g["lon_deg"]) * RAD,
                                       float(g["alt_km"]) * 1e3, float(g["speed_m_s"]),
                                       float(g["azimuth_deg"]) * RAD, float(g["flight_path_deg"]) * RAD,
                                       theta0, bool(g.get("earth_relative", False)))
    raise ValueError("initial.type must be kepler | cartesian | tle | geographic")


def constellation_states(cfg, r0, v0):
    c = cfg.get("constellation", {})
    n = max(1, min(int(c.get("count", 1)), 60))
    if n == 1:
        return [(r0, v0, "SAT-1")]
    planes = max(1, min(int(c.get("planes", 1)), n))
    per = int(math.ceil(n / planes))
    a, e, inc, raan, argp, nu, u = F.cart_to_kepler(r0, v0)
    rs = float(c.get("raan_spread_deg", 0.0)) * RAD
    ps = float(c.get("phase_spread_deg", 360.0)) * RAD
    wf = float(c.get("walker_f", 0))
    off = c.get("altitude_offset_km", [0.0, 0.0])
    out = []
    for k in range(n):
        p, j = k % planes, k // planes
        d_raan = rs * p / planes if abs(rs - TWOPI) < 1e-6 or planes == 1 else rs * p / (planes - 1)
        d_ph = (ps * j / per if abs(ps - TWOPI) < 1e-6 or per == 1 else ps * j / (per - 1))
        d_ph += wf * TWOPI * p / n
        da = (float(off[0]) + (float(off[1]) - float(off[0])) * (k / (n - 1))) * 1e3
        ak = a + da
        # keep perigee radius shift consistent: scale e so that a(1-e) and a(1+e) both move by da
        ek = e * a / ak
        r, v = F.kepler_to_cart(ak, ek, inc, raan + d_raan, argp, nu + d_ph)
        out.append((r, v, f"SAT-{k + 1}"))
    return out


# ------------------------------------------------------------------ helpers
def footprint_circle(lat, lon, h_sat, el_min, n=72):
    """Ground-station visibility region for a satellite at altitude h_sat (spherical Earth)."""
    lam = math.acos(min(1.0, RE / (RE + h_sat) * math.cos(el_min))) - el_min
    pts = []
    for k in range(n + 1):
        az = TWOPI * k / n
        la = math.asin(math.sin(lat) * math.cos(lam) + math.cos(lat) * math.sin(lam) * math.cos(az))
        lo = lon + math.atan2(math.sin(az) * math.sin(lam) * math.cos(lat),
                              math.cos(lam) - math.sin(lat) * math.sin(la))
        pts.append([round(la * DEG, 4), round(((lo * DEG + 180) % 360) - 180, 4)])
    return pts, lam * RE


def _latlon(p_ecef):
    la, lo, _h = F.ecef_to_geodetic(p_ecef)
    return la * DEG, lo * DEG


COLUMNS = [
    "t", "x", "y", "z", "vx", "vy", "vz", "sma_km", "ecc", "inc_deg", "raan_deg", "argp_deg", "nu_deg",
    "alt_km", "alt_perigee_km", "alt_apogee_km", "lat_deg", "lon_deg", "speed", "fpa_deg",
    "q0", "q1", "q2", "q3", "roll_deg", "pitch_deg", "yaw_deg", "aoa_deg", "sideslip_deg",
    "wx_deg_s", "wy_deg_s", "wz_deg_s", "nadir_err_deg", "att_err_deg",
    "eclipse", "illum", "sun_beta_deg",
    "gs", "gs_range_km", "gs_elev_deg", "fspl_dB",
    "p_solar_W", "p_panel1_W", "p_panel2_W", "p_thruster_W", "battery_Wh",
    "rho", "temp_K", "molar_mass", "knudsen", "ne_m3", "nmf2_m3", "hmf2_km",
    "b_total_nT", "b_east_nT", "b_north_nT", "b_up_nT", "b_body_x_nT", "b_body_y_nT", "b_body_z_nT",
    "drag_mN", "lift_mN", "cd_eff", "front_area_m2", "thrust_mN", "thruster_on", "thrust_avail_mN",
    "beam_current_A", "mass_kg", "dv_m_s",
    "tq_ctrl_x", "tq_ctrl_y", "tq_ctrl_z", "tq_sat", "tq_aero_uNm", "tq_gg_uNm",
    "cam_range_km", "cam_lat_deg", "cam_lon_deg", "cam_incidence_deg", "gsd_x_m", "gsd_y_m",
    "smear_px", "smear_att_px", "swath_km", "swl_lat", "swl_lon", "swr_lat", "swr_lon",
]


# ------------------------------------------------------------------ single satellite
def simulate_one(cfg, r0, v0, name, epoch, shared, steps_budget):
    mdl = cfg["models"]
    sc = cfg["spacecraft"]
    att = cfg["attitude"]
    cam = cfg["camera"]
    dt = float(cfg["dt_s"])
    dur = float(cfg["duration_s"])
    nsteps = int(round(dur / dt))
    kout = max(1, int(round(float(cfg["output_dt_s"]) / dt)))
    atm = shared["atm"]
    iono = shared["iono"]
    rng = random.Random(int(cfg.get("seed", 1)) + shared["sat_index"] * 7919)
    warnings = []

    # ---- spacecraft
    lx, ly, lz = (float(x) for x in sc["box_m"])
    com = tuple(float(x) for x in sc.get("com_offset_m", (0, 0, 0)))
    m_dry = float(sc["mass_kg"])
    prop0 = max(0.0, float(sc.get("propellant_kg", 0.0)))
    m0 = m_dry + prop0
    inertia = sc.get("inertia_kgm2")
    if not inertia:
        inertia = [m0 / 12 * (ly * ly + lz * lz), m0 / 12 * (lx * lx + lz * lz), m0 / 12 * (lx * lx + ly * ly)]
    Ix, Iy, Iz = (float(x) for x in inertia)
    Tw = float(sc.get("wall_temp_K", 300.0))
    sn, st = float(sc.get("sigma_n", 1.0)), float(sc.get("sigma_t", 1.0))
    kn_c, kn_f = float(sc.get("kn_continuum", 0.01)), float(sc.get("kn_free_molecular", 10.0))
    Lref = max(lx, ly, lz)
    box = box_panels(lx, ly, lz, com)
    half = {"x": lx / 2, "y": ly / 2, "z": lz / 2}

    # ---- solar panels
    panels = []
    for pc in sc.get("panels", [])[:2]:
        if not pc.get("enabled", True):
            panels.append(None)
            continue
        nrm = axis(pc.get("normal", "-z"))
        sh_name = str(pc.get("shaft", "y")).strip().lower()[-1]
        shaft = axis(sh_name)
        A = float(pc["width_m"]) * float(pc["length_m"])
        deployed = str(pc.get("mount", "body")).lower() == "deployed"
        tracking = bool(pc.get("sun_tracking", False)) and deployed
        if tracking and abs(dot(nrm, shaft)) > 0.99:
            nrm = axis("z" if sh_name != "z" else "x")
        side = 1.0 if float(pc.get("side", 1)) >= 0 else -1.0
        pos = scale(shaft, side * (half[sh_name] + 0.5 * float(pc["length_m"])))
        arm = sub(pos, com)
        panels.append({"n": nrm, "A": A, "deployed": deployed, "tracking": tracking, "shaft": shaft,
                       "arm": arm, "eff": float(pc.get("efficiency", 0.29))})
    while len(panels) < 2:
        panels.append(None)
    batt_cap = float(sc.get("battery_Wh", 0.0)) * 3600.0
    batt = batt_cap
    bus = float(sc.get("bus_load_W", 0.0))

    # ---- attitude
    dyn = bool(att.get("dynamics", True))
    law = str(att.get("law", "nadir")).lower()
    if law not in ATT_LAWS:
        raise ValueError(f"attitude.law must be one of {ATT_LAWS}")
    tmax = [abs(float(x)) for x in att.get("max_torque_Nm", (1e-3, 1e-3, 1e-3))]
    sig_det = float(att.get("determination_accuracy_deg", 0.0)) * RAD
    wn = float(att.get("bandwidth_rad_s", 0.05))
    zeta = float(att.get("damping", 1.0))
    if dyn and law != "none" and wn * dt > 0.4:
        warnings.append(f"controller bandwidth reduced to {0.4 / dt:.3g} rad/s to stay stable with dt = {dt} s")
        wn = 0.4 / dt
    Kp = (Ix * wn * wn, Iy * wn * wn, Iz * wn * wn)
    Kd = (2 * zeta * Ix * wn, 2 * zeta * Iy * wn, 2 * zeta * Iz * wn)
    use_gg = bool(mdl.get("gravity_gradient", True))
    tau_corr = 30.0
    phi_n = math.exp(-dt / tau_corr)
    sig_n = sig_det * math.sqrt(max(0.0, 1 - phi_n * phi_n))
    det_err = [rng.gauss(0, sig_det) for _ in range(3)]

    # ---- propulsion / camera
    thr = Thruster(cfg.get("thruster", {}))
    t_axis = axis(thr.axis_name)
    fovx, fovy = (float(x) * RAD for x in cam["fov_deg"])
    npx, npy = (float(x) for x in cam["pixels"])
    ifov_x = 2 * math.tan(fovx / 2) / npx
    ifov_y = 2 * math.tan(fovy / 2) / npy
    shutter = float(cam["shutter_s"])
    edge_l = unit((0.0, math.tan(fovy / 2), 1.0))
    edge_r = unit((0.0, -math.tan(fovy / 2), 1.0))

    gdeg = int(mdl.get("gravity_degree", 2))
    use_sun, use_moon = bool(mdl.get("sun", True)), bool(mdl.get("moon", True))
    day0 = F.mjd2000(epoch)
    stations = shared["stations"]
    freq = float(cfg.get("comms", {}).get("frequency_MHz", 2245.0)) * 1e6

    def target_matrix(r, v, sun_hat, q_hold):
        nadir = scale(unit(r), -1.0)
        if law in ("nadir", "none"):
            return triad((0, 0, 1.0), nadir, (1.0, 0, 0), v)
        if law == "ram":
            wnd = env.get("wind", (0.0, 0.0, 0.0))
            vr = (v[0] + OMEGA_E * r[1] - wnd[0], v[1] - OMEGA_E * r[0] - wnd[1], v[2] - wnd[2])
            return triad((1.0, 0, 0), vr, (0, 0, 1.0), nadir)
        if law == "max_power":
            p = panels[0] or panels[1]
            if p is None:
                return triad((0, 0, 1.0), nadir, (1.0, 0, 0), v)
            if p["tracking"]:
                if abs(p["shaft"][2]) > 0.9:      # shaft along z: nadir pointing already optimal
                    return triad((0, 0, 1.0), nadir, (1.0, 0, 0), v)
                c = cross(nadir, sun_hat)
                if dot(c, v) < 0 and abs(p["shaft"][0]) > 0.9:
                    c = scale(c, -1.0)           # keep +x roughly forward (yaw steering)
                return triad((0, 0, 1.0), nadir, p["shaft"], c)
            n = p["n"]
            if abs(n[2]) > 0.9:
                return triad(n, sun_hat, (1.0, 0, 0), v)
            return triad(n, sun_hat, (0, 0, 1.0), nadir)
        return qmat(q_hold)

    # ---- initial attitude
    theta = F.gmst(day0)
    moon, sun = F.soluna(day0)
    sun_hat = unit(sub(sun, r0))
    q_hold = quat_from_mat(triad((0, 0, 1.0), scale(unit(r0), -1.0), (1.0, 0, 0), v0))
    q = quat_from_mat(target_matrix(r0, v0, sun_hat, q_hold))
    off = [float(x) * RAD for x in att.get("initial_offset_deg", (0, 0, 0))]
    q = qnorm(qmul(q, quat_from_euler321(off[2], off[1], off[0])))
    if law == "inertial":
        q_hold = q
    n_orb = math.sqrt(MU / norm(r0) ** 3)
    w = [float(x) * RAD for x in att.get("initial_rates_deg_s", (0, 0, 0))]
    if law in ("nadir", "ram", "none", "max_power"):
        # orbital rate about -y of the LVLH frame, expressed in body axes
        w_i = scale(unit(cross(r0, v0)), n_orb)
        wb = mtv(qmat(q), w_i)
        w = [w[0] + wb[0], w[1] + wb[1], w[2] + wb[2]] if law != "max_power" else w
    s = [r0[0], r0[1], r0[2], v0[0], v0[1], v0[2], q[0], q[1], q[2], q[3], w[0], w[1], w[2], m0]

    env = {"wind": (0.0, 0.0, 0.0)}
    diag = {}
    has_wind = atm.wind_e != 0.0 or atm.wind_n != 0.0

    def deriv(s, want_diag=False):
        rx, ry, rz, vx, vy, vz = s[0], s[1], s[2], s[3], s[4], s[5]
        q = (s[6], s[7], s[8], s[9])
        wx, wy, wz = s[10], s[11], s[12]
        m = s[13]
        r = (rx, ry, rz)
        ax, ay, az = accel_earth(r, gdeg) if gdeg >= 2 else accel_earth(r, 0)
        if use_sun or use_moon:
            a3 = accel_sun_moon(r, env["sun"], env["moon"], use_sun, use_moon)
            ax += a3[0]; ay += a3[1]; az += a3[2]
        R = qmat(q)
        wnd = env["wind"]
        vr = (vx + OMEGA_E * ry - wnd[0], vy - OMEGA_E * rx - wnd[1], vz - wnd[2])
        V = math.sqrt(vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2])
        ub = mtv(R, (vr[0] / V, vr[1] / V, vr[2] / V))
        fa = aero_force_torque(env["panels"], ub, V, env["rho"], env["T"], env["M"], Tw, sn, st, env["wfm"])
        th = env["thrust"]
        fb = (fa[0] + th * t_axis[0], fa[1] + th * t_axis[1], fa[2] + th * t_axis[2])
        fi = mv(R, fb)
        ax += fi[0] / m; ay += fi[1] / m; az += fi[2] / m
        if not dyn:
            if want_diag:
                diag.update(fa=fa, ub=ub, V=V, tc=(0.0, 0.0, 0.0), sat=0, tgg=(0.0, 0.0, 0.0))
            return [vx, vy, vz, ax, ay, az, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -env["mdot"]]
        tx, ty, tz = fa[3], fa[4], fa[5]
        tgg = (0.0, 0.0, 0.0)
        if use_gg:
            rm = math.sqrt(rx * rx + ry * ry + rz * rz)
            nb = mtv(R, (rx / rm, ry / rm, rz / rm))
            k = 3.0 * MU / (rm * rm * rm)
            tgg = (k * (Iz - Iy) * nb[1] * nb[2], k * (Ix - Iz) * nb[2] * nb[0], k * (Iy - Ix) * nb[0] * nb[1])
            tx += tgg[0]; ty += tgg[1]; tz += tgg[2]
        tc = (0.0, 0.0, 0.0)
        sat = 0
        if law != "none":
            qm = qmul(q, env["dq"])
            qe = qmul(env["qt_c"], qm)
            sg = 2.0 if qe[0] >= 0 else -2.0
            wr = mtv(R, env["w_ref"])
            c0 = -Kp[0] * sg * qe[1] - Kd[0] * (wx - wr[0])
            c1 = -Kp[1] * sg * qe[2] - Kd[1] * (wy - wr[1])
            c2 = -Kp[2] * sg * qe[3] - Kd[2] * (wz - wr[2])
            if abs(c0) > tmax[0]: c0 = math.copysign(tmax[0], c0); sat = 1
            if abs(c1) > tmax[1]: c1 = math.copysign(tmax[1], c1); sat = 1
            if abs(c2) > tmax[2]: c2 = math.copysign(tmax[2], c2); sat = 1
            tc = (c0, c1, c2)
            tx += c0; ty += c1; tz += c2
        # Euler equations (MiticoDerivative: pd, qd, rd)
        dwx = (tx + (Iy - Iz) * wy * wz) / Ix
        dwy = (ty + (Iz - Ix) * wz * wx) / Iy
        dwz = (tz + (Ix - Iy) * wx * wy) / Iz
        qw, qx, qy, qz = q
        dq0 = 0.5 * (-qx * wx - qy * wy - qz * wz)
        dq1 = 0.5 * (qw * wx + qy * wz - qz * wy)
        dq2 = 0.5 * (qw * wy - qx * wz + qz * wx)
        dq3 = 0.5 * (qw * wz + qx * wy - qy * wx)
        if want_diag:
            diag.update(fa=fa, ub=ub, V=V, tc=tc, sat=sat, tgg=tgg)
        return [vx, vy, vz, ax, ay, az, dq0, dq1, dq2, dq3, dwx, dwy, dwz, -env["mdot"]]

    cols = {c: [] for c in COLUMNS}
    dv_total = 0.0
    status = "completed"
    events = []
    last_gs = 0
    last_ecl = None
    steps_done = 0
    N14 = range(14)

    for i in range(nsteps + 1):
        t = i * dt
        day = day0 + t / 86400.0
        theta = F.gmst(day)
        moon, sun = F.soluna(day)
        r = (s[0], s[1], s[2]); v = (s[3], s[4], s[5])
        p_ecef = F.eci_to_ecef(r, theta)
        lat, lon, alt = F.ecef_to_geodetic(p_ecef)
        if alt < REENTRY_ALT:
            status = "decayed"
            events.append({"t": t, "event": f"altitude below {REENTRY_ALT / 1e3:.0f} km - re-entry, run stopped"})
            break
        when = epoch + timedelta(seconds=t)
        rho, T, Mm = atm(alt, lat, lon, when)
        if has_wind:
            e_h = unit((-r[1], r[0], 0.0))
            n_h = cross(unit(r), e_h)
            wind_i = (atm.wind_e * e_h[0] + atm.wind_n * n_h[0], atm.wind_e * e_h[1] + atm.wind_n * n_h[1],
                      atm.wind_e * e_h[2] + atm.wind_n * n_h[2])
            env["wind"] = wind_i
        wfm = fm_weight(knudsen(rho, Mm, Lref), kn_c, kn_f)
        ecl, illum = F.eclipse(r, sun)
        rs = sub(sun, r)
        d_sun = norm(rs)
        sun_hat = scale(rs, 1.0 / d_sun)

        # ---- attitude target now and one step ahead (for the reference rate)
        Rt = target_matrix(r, v, sun_hat, q_hold)
        qt = quat_from_mat(Rt)
        g = accel_earth(r, 0)
        r1 = (r[0] + v[0] * dt + 0.5 * g[0] * dt * dt, r[1] + v[1] * dt + 0.5 * g[1] * dt * dt,
              r[2] + v[2] * dt + 0.5 * g[2] * dt * dt)
        v1 = (v[0] + g[0] * dt, v[1] + g[1] * dt, v[2] + g[2] * dt)
        qt1 = quat_from_mat(target_matrix(r1, v1, sun_hat, q_hold))
        w_ref = mv(Rt, scale(rotvec_from_quat(qmul(qconj(qt), qt1)), 1.0 / dt))   # inertial
        if sig_det > 0:
            det_err = [phi_n * e + sig_n * rng.gauss(0, 1) for e in det_err]
            dq = quat_from_rotvec(det_err)
        else:
            dq = (1.0, 0.0, 0.0, 0.0)
        if not dyn:
            if law == "none":
                qk = (s[6], s[7], s[8], s[9])
            else:
                qk = qnorm(qmul(qt, qconj(dq)))
                wb = mtv(qmat(qk), w_ref)
                s[10], s[11], s[12] = wb
            s[6], s[7], s[8], s[9] = qk
        q = (s[6], s[7], s[8], s[9])
        R = qmat(q)
        sun_b = mtv(R, sun_hat)

        # ---- solar panels: tracking normals, power, aero plates
        plist = list(box)
        p_w = [0.0, 0.0]
        flux = SOLAR_CONST * (AU / d_sun) ** 2 * illum
        for k, p in enumerate(panels):
            if p is None:
                continue
            n = p["n"]
            if p["tracking"]:
                sh = p["shaft"]
                d = dot(sun_b, sh)
                perp = (sun_b[0] - sh[0] * d, sun_b[1] - sh[1] * d, sun_b[2] - sh[2] * d)
                if norm(perp) > 1e-6 and illum > 0:
                    n = unit(perp)
                    p["n_cur"] = n
                else:
                    n = p.get("n_cur", n)
            c = dot(n, sun_b)
            if c > 0:
                p_w[k] = flux * p["A"] * p["eff"] * c
            if p["deployed"]:
                plist.append((n, p["A"], p["arm"]))
                plist.append(((-n[0], -n[1], -n[2]), p["A"], p["arm"]))
        p_solar = p_w[0] + p_w[1]

        env.update(sun=sun, moon=moon, rho=rho, T=T, M=Mm, wfm=wfm, panels=plist, thrust=0.0, mdot=0.0,
                   qt_c=qconj(qt), w_ref=w_ref, dq=dq)

        # ---- thrust command (needs the aerodynamic force at the current state)
        wnd = env["wind"]
        vr = (v[0] + OMEGA_E * r[1] - wnd[0], v[1] - OMEGA_E * r[0] - wnd[1], v[2] - wnd[2])
        V = norm(vr)
        ub = mtv(R, scale(vr, 1.0 / V))
        fa = aero_force_torque(plist, ub, V, rho, T, Mm, Tw, sn, st, wfm)
        a_front = projected_area(box, ub)
        a_front_all = projected_area(plist, ub)
        drag = -(fa[0] * ub[0] + fa[1] * ub[1] + fa[2] * ub[2])
        lift = math.sqrt(max(0.0, fa[0] ** 2 + fa[1] ** 2 + fa[2] ** 2 - drag * drag))
        need_el = thr.law in ("perigee", "apogee") or (i % kout == 0)
        if need_el:
            el = F.cart_to_kepler(r, v)
        t_av, mdot_av = thr.available(rho, V, a_front)
        prop_left = s[13] - m_dry
        if thr.mode == "conventional" and prop_left <= 0:
            t_av = 0.0
        drag_along = -(fa[0] * t_axis[0] + fa[1] * t_axis[1] + fa[2] * t_axis[2])
        thrust = thr.command(t, t_av, drag_along, el[5] if need_el else 0.0, 0.0)
        mdot = mdot_av * (thrust / t_av) if t_av > 0 else 0.0
        p_thr, i_beam = thr.electric_power(thrust, mdot, Mm)
        if thr.power_limited and thrust > 0:
            avail = p_solar - bus + (batt / dt if batt_cap > 0 else 0.0)
            if p_thr > avail:
                f = max(0.0, avail / p_thr)
                thrust *= f; mdot *= f
                p_thr, i_beam = thr.electric_power(thrust, mdot, Mm)
        env["thrust"] = thrust
        env["mdot"] = mdot if thr.mode == "conventional" else 0.0
        if batt_cap > 0:
            batt = max(0.0, min(batt_cap, batt + (p_solar - bus - p_thr) * dt))

        # ---- derivative at step start (also diagnostics)
        k1 = deriv(s, True)

        # ---- output
        if i % kout == 0:
            a_, e_, inc_, raan_, argp_, nu_, u_ = el
            Rl = F.lvlh_matrix(r, v)
            Rlb = mmul(mT(Rl), R)
            yaw, pitch, roll = euler321_from_mat(Rlb)
            aoa = math.atan2(ub[2], ub[0])
            ssl = math.asin(max(-1.0, min(1.0, ub[1])))
            zb_i = (R[0][2], R[1][2], R[2][2])
            nadir = scale(unit(r), -1.0)
            nad_err = math.acos(max(-1.0, min(1.0, dot(zb_i, nadir))))
            qe = qmul(qconj(qt), q)
            att_err = 2 * math.acos(min(1.0, abs(qe[0])))
            hn = unit(cross(r, v))
            beta = math.asin(max(-1.0, min(1.0, dot(hn, unit(sun)))))
            # ground stations
            gs_i, gs_rng, gs_el = 0, None, None
            for k, stn in enumerate(stations):
                d = sub(p_ecef, stn["p"])
                dm = norm(d)
                elv = math.asin(max(-1.0, min(1.0, dot(d, stn["up"]) / dm)))
                if elv >= stn["elmin"] and (gs_el is None or elv > gs_el):
                    gs_i, gs_rng, gs_el = k + 1, dm, elv
            if gs_i != last_gs:
                if gs_i and last_gs:
                    events.append({"t": t, "event": f"best link moves to {stations[gs_i - 1]['name']}"})
                elif gs_i:
                    events.append({"t": t, "event": f"AOS {stations[gs_i - 1]['name']}"})
                elif last_gs:
                    events.append({"t": t, "event": f"LOS {stations[last_gs - 1]['name']}"})
                last_gs = gs_i
            if last_ecl is not None and ecl != last_ecl:
                events.append({"t": t, "event": ("sunlight", "penumbra", "umbra")[ecl]})
            last_ecl = ecl
            # camera
            cam_rng = cam_lat = cam_lon = cam_inc = gsdx = gsdy = smear = smear_att = None
            swath = sll = slo = srl = sro = None
            zb_e = F.eci_to_ecef(zb_i, theta)
            gp, dist = F.ray_ellipsoid(p_ecef, zb_e)
            wb = (s[10], s[11], s[12])
            if gp is not None:
                cam_rng = dist
                gla, glo, _ = F.ecef_to_geodetic(gp)
                cam_lat, cam_lon = gla * DEG, glo * DEG
                upg = (math.cos(gla) * math.cos(glo), math.cos(gla) * math.sin(glo), math.sin(gla))
                cam_inc = math.acos(max(-1.0, min(1.0, -dot(zb_e, upg))))
                gsdx, gsdy = dist * ifov_x, dist * ifov_y
                P = F.ecef_to_eci(gp, theta)
                rho_v = sub(P, r)
                rho_d = sub(cross((0.0, 0.0, OMEGA_E), P), v)
                uh = scale(rho_v, 1.0 / dist)
                perp = sub(rho_d, scale(uh, dot(uh, rho_d)))
                ud_b = sub(mtv(R, scale(perp, 1.0 / dist)), cross(wb, (0.0, 0.0, 1.0)))
                smear = math.hypot(ud_b[0] / ifov_x, ud_b[1] / ifov_y) * shutter
            w_lvlh_b = mtv(R, scale(hn, norm(cross(r, v)) / dot(r, r)))
            wrel = sub(wb, w_lvlh_b)
            sm = cross(wrel, (0.0, 0.0, 1.0))
            smear_att = math.hypot(sm[0] / ifov_x, sm[1] / ifov_y) * shutter
            pl, _d1 = F.ray_ellipsoid(p_ecef, F.eci_to_ecef(mv(R, edge_l), theta))
            pr, _d2 = F.ray_ellipsoid(p_ecef, F.eci_to_ecef(mv(R, edge_r), theta))
            if pl is not None and pr is not None:
                sll, slo = _latlon(pl)
                srl, sro = _latlon(pr)
                swath = norm(sub(pl, pr))
            cos_sza = dot(unit(r), unit(sun))
            ne = iono(alt, cos_sza, t)
            qdyn = 0.5 * rho * V * V
            tc = diag["tc"]; ta = diag["fa"]; tg = diag["tgg"]
            row = (t, r[0], r[1], r[2], v[0], v[1], v[2], a_ / 1e3, e_, inc_ * DEG, raan_ * DEG, argp_ * DEG,
                   nu_ * DEG, alt / 1e3, (a_ * (1 - e_) - RE) / 1e3, (a_ * (1 + e_) - RE) / 1e3, lat * DEG,
                   lon * DEG, norm(v), math.asin(dot(r, v) / (norm(r) * norm(v))) * DEG,
                   q[0], q[1], q[2], q[3], roll * DEG, pitch * DEG, yaw * DEG, aoa * DEG, ssl * DEG,
                   wb[0] * DEG, wb[1] * DEG, wb[2] * DEG, nad_err * DEG, att_err * DEG,
                   ecl, illum, beta * DEG,
                   gs_i, gs_rng / 1e3 if gs_rng else None, gs_el * DEG if gs_el is not None else None,
                   20 * math.log10(4 * math.pi * gs_rng * freq / C_LIGHT) if gs_rng else None,
                   p_solar, p_w[0], p_w[1], p_thr, batt / 3600.0 if batt_cap > 0 else None,
                   rho, T, Mm, knudsen(rho, Mm, Lref), ne, None, None,
                   None, None, None, None, None, None, None,
                   drag * 1e3, lift * 1e3, drag / (qdyn * a_front_all) if qdyn * a_front_all > 0 else None,
                   a_front_all, thrust * 1e3, 1 if thrust > 0 else 0, t_av * 1e3, i_beam, s[13], dv_total,
                   tc[0], tc[1], tc[2], diag["sat"],
                   math.sqrt(ta[3] ** 2 + ta[4] ** 2 + ta[5] ** 2) * 1e6,
                   math.sqrt(tg[0] ** 2 + tg[1] ** 2 + tg[2] ** 2) * 1e6,
                   cam_rng / 1e3 if cam_rng else None, cam_lat, cam_lon,
                   cam_inc * DEG if cam_inc is not None else None, gsdx, gsdy, smear, smear_att,
                   swath / 1e3 if swath else None, sll, slo, srl, sro)
            for c, val in zip(COLUMNS, row):
                cols[c].append(val)
        if i == nsteps:
            break
        if steps_budget[0] <= 0:
            status = "truncated"
            events.append({"t": t, "event": "step budget exhausted - run truncated"})
            break
        steps_budget[0] -= 1

        # ---- RK4 step
        h2 = 0.5 * dt
        k2 = deriv([s[j] + h2 * k1[j] for j in N14])
        k3 = deriv([s[j] + h2 * k2[j] for j in N14])
        k4 = deriv([s[j] + dt * k3[j] for j in N14])
        s = [s[j] + dt / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in N14]
        qn = math.sqrt(s[6] ** 2 + s[7] ** 2 + s[8] ** 2 + s[9] ** 2)
        s[6] /= qn; s[7] /= qn; s[8] /= qn; s[9] /= qn
        dv_total += thrust / s[13] * dt
        steps_done += 1

    # ---- along-track models evaluated after the run (vectorised): IRI ionosphere, IGRF field
    if cols["t"]:
        alt_km = cols["alt_km"]
        if iono.use_iri:
            try:
                cols["ne_m3"], cols["nmf2_m3"], cols["hmf2_km"] = iri_track(
                    epoch, cols["t"], cols["lat_deg"], cols["lon_deg"], alt_km, iono.f107)
            except Exception as ex:
                warnings.append(f"IRI evaluation failed ({ex}); electron density is from the Chapman layer")
        if bool(mdl.get("magnetic_field", True)):
            try:
                be, bn, bu = igrf_track(epoch, cols["lat_deg"], cols["lon_deg"], alt_km)
                bx, by, bz, bt = [], [], [], []
                for j in range(len(be)):
                    b_e = enu_to_ecef(be[j], bn[j], bu[j], cols["lat_deg"][j], cols["lon_deg"][j])
                    b_i = F.ecef_to_eci(b_e, F.gmst(day0 + cols["t"][j] / 86400.0))
                    bb = mtv(qmat((cols["q0"][j], cols["q1"][j], cols["q2"][j], cols["q3"][j])), b_i)
                    bx.append(bb[0]); by.append(bb[1]); bz.append(bb[2])
                    bt.append(math.sqrt(be[j] ** 2 + bn[j] ** 2 + bu[j] ** 2))
                cols.update(b_east_nT=be, b_north_nT=bn, b_up_nT=bu, b_total_nT=bt,
                            b_body_x_nT=bx, b_body_y_nT=by, b_body_z_nT=bz)
            except Exception as ex:
                warnings.append(f"IGRF evaluation failed ({ex}); no magnetic field output")

    def rnd(x):
        if x is None:
            return None
        if isinstance(x, int):
            return x
        if x != x or x in (float("inf"), float("-inf")):
            return None
        return float(f"{x:.7g}")

    out_cols = {c: [rnd(x) for x in vals] for c, vals in cols.items()}
    # keep full precision for position / velocity
    for c in ("x", "y", "z", "vx", "vy", "vz", "t"):
        out_cols[c] = [float(f"{x:.10g}") for x in cols[c]]
    summary = {}
    if cols["t"]:
        alt_c = cols["alt_km"]
        n = len(cols["t"])
        summary = {
            "status": status, "steps": steps_done, "final_time_s": cols["t"][-1],
            "alt_start_km": rnd(alt_c[0]), "alt_end_km": rnd(alt_c[-1]),
            "mean_sma_change_km": rnd(_orbit_mean_change(cols["t"], cols["sma_km"])),
            "eclipse_fraction": rnd(sum(1 for x in cols["eclipse"] if x == 2) / n),
            "contact_fraction": rnd(sum(1 for x in cols["gs"] if x) / n),
            "mean_power_W": rnd(sum(cols["p_solar_W"]) / n),
            "mean_drag_mN": rnd(sum(cols["drag_mN"]) / n),
            "mean_thrust_mN": rnd(sum(cols["thrust_mN"]) / n),
            "thruster_duty": rnd(sum(cols["thruster_on"]) / n),
            "propellant_used_kg": rnd(m0 - s[13]),
            "delta_v_m_s": rnd(dv_total),
            "max_nadir_error_deg": rnd(max(cols["nadir_err_deg"])),
            "mean_gsd_m": rnd(_mean(cols["gsd_x_m"])),
            "max_smear_px": rnd(max((x for x in cols["smear_px"] if x is not None), default=None)),
        }
    return {"name": name, "columns": out_cols, "summary": summary, "events": events[:500], "warnings": warnings}


def _orbit_mean_change(t, sma):
    """Change of the orbit-averaged semi-major axis between the first and the last revolution
    (removes the short-period J2 oscillation of the osculating value)."""
    period = TWOPI * math.sqrt((sma[0] * 1e3) ** 3 / MU)
    if t[-1] < 2 * period:
        return sma[-1] - sma[0]
    first = [a for tt, a in zip(t, sma) if tt <= period]
    last = [a for tt, a in zip(t, sma) if tt >= t[-1] - period]
    return sum(last) / len(last) - sum(first) / len(first)


def _mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


# ------------------------------------------------------------------ top level
def simulate(user_cfg):
    cfg = merge(default_config(), user_cfg or {})
    epoch = F.parse_epoch(cfg["epoch"])
    dt = float(cfg["dt_s"])
    dur = float(cfg["duration_s"])
    if dt <= 0 or dur <= 0:
        raise ValueError("dt_s and duration_s must be positive")
    if float(cfg["output_dt_s"]) < dt:
        cfg["output_dt_s"] = dt
    day0 = F.mjd2000(epoch)
    theta0 = F.gmst(day0)
    r0, v0 = initial_state(cfg, epoch, theta0)
    alt0 = F.ecef_to_geodetic(F.eci_to_ecef(r0, theta0))[2]
    if alt0 < REENTRY_ALT:
        raise ValueError(f"initial altitude {alt0 / 1e3:.1f} km is below {REENTRY_ALT / 1e3:.0f} km")
    sats = constellation_states(cfg, r0, v0)
    warnings = []
    nsteps = int(round(dur / dt))
    if nsteps * len(sats) > MAX_STEPS:
        warnings.append(f"{nsteps * len(sats)} integration steps requested; limited to {MAX_STEPS}. "
                        "Increase dt_s (use attitude.dynamics = false for long runs) or shorten the run.")
    if bool(cfg["attitude"].get("dynamics", True)) and dt > 5:
        warnings.append("attitude dynamics with dt > 5 s is inaccurate; use dt <= 2 s or switch dynamics off")
    atm = Atmosphere(cfg["atmosphere"])
    if atm.warning:
        warnings.append(atm.warning)
    iono = Ionosphere(cfg.get("ionosphere", {}), f107=atm.f107)
    if iono.warning:
        warnings.append(iono.warning)
    stations = []
    st_out = []
    for g in (cfg.get("ground_stations") or [])[:10]:
        la, lo = float(g["lat_deg"]) * RAD, float(g["lon_deg"]) * RAD
        elmin = float(g.get("min_elevation_deg", 5.0)) * RAD
        stations.append({"name": g.get("name", "GS"), "p": F.geodetic_to_ecef(la, lo, float(g.get("alt_m", 0.0))),
                         "up": (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la)),
                         "elmin": elmin})
        circ, radius = footprint_circle(la, lo, max(alt0, 100e3), elmin)
        st_out.append({"name": g.get("name", "GS"), "lat_deg": float(g["lat_deg"]), "lon_deg": float(g["lon_deg"]),
                       "min_elevation_deg": float(g.get("min_elevation_deg", 5.0)),
                       "visibility_circle": circ, "visibility_radius_km": round(radius / 1e3, 1)})
    budget = [MAX_STEPS]
    results = []
    for k, (r, v, name) in enumerate(sats):
        shared = {"atm": atm, "iono": iono, "stations": stations, "sat_index": k}
        res = simulate_one(cfg, r, v, name, epoch, shared, budget)
        warnings.extend(f"{name}: {w}" for w in res.pop("warnings"))
        results.append(res)
    return {"meta": {"epoch": epoch.isoformat(), "dt_s": dt, "output_dt_s": float(cfg["output_dt_s"]),
                     "atmosphere_model": atm.model, "frame": "mean equatorial of date (ECI), SI units",
                     "columns": COLUMNS, "version": "0.1.0"},
            "config": cfg, "stations": st_out, "satellites": results, "warnings": warnings}
