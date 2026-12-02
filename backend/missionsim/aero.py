"""Panel aerodynamics for rarefied flow (VLEO .. re-entry), forces and torques on a box + plates.

Port of the per-panel kernel of AeroCalc.pas (Calc): free-molecular pressure / shear coefficients
(diffuse re-emission, wall temperature T_w), modified Newton for the windward continuum side and
the cosine blend in log10(Kn) between KnStart (continuum) and KnEnd (free molecular).
AeroCalc integrated a body of revolution in 72 strips; here the same kernel is applied to the
flat faces of the box and to deployed solar panels. Extension: accommodation coefficients
sigma_n / sigma_t (the original is the fully diffuse case sigma = 1).
No mutual shadowing between panels (simplified panel model, as in the original).
"""
import math

SQRTPI = math.sqrt(math.pi)


def fm_coeffs(xx, S, sin_t, Tr, sn=1.0, st=1.0):
    """Free-molecular c_p and c_f referenced to q = 1/2 rho V^2.
    xx = S * cos(angle between outward normal and velocity) (>0 windward), Tr = T_wall/T_inf."""
    ex = math.exp(-xx * xx) if abs(xx) < 26 else 0.0
    er = 1.0 + math.erf(xx)
    sq = math.sqrt(Tr)
    cp = (((2 - sn) * xx / SQRTPI + 0.5 * sn * sq) * ex
          + ((2 - sn) * (0.5 + xx * xx) + 0.5 * sn * SQRTPI * sq * xx) * er) / (S * S)
    cf = st * sin_t / S * (ex / SQRTPI + xx * er)
    return cp, cf


def newton_cp0(M, kappa=1.4):
    """Stagnation pressure coefficient behind a normal shock (AeroCalc c_p0)."""
    M = max(M, 1.05)
    return 2.0 * ((0.5 * (kappa + 1.0)) ** (kappa / (kappa - 1.0)) * M ** (2 * kappa / (kappa - 1.0))
                  / (2 * kappa * M * M / (kappa + 1.0) - (kappa - 1.0) / (kappa + 1.0)) ** (1.0 / (kappa - 1.0))
                  - 1.0) / (M * M * kappa)


def fm_weight(Kn, kn_cont=0.01, kn_fm=10.0):
    """1 = free molecular, 0 = continuum, cosine blend in log10(1/Kn) (AeroCalc / RESTderivative)."""
    if Kn >= kn_fm:
        return 1.0
    if Kn <= kn_cont:
        return 0.0
    return 0.5 + 0.5 * math.cos(math.pi * (math.log10(1.0 / Kn) - math.log10(1.0 / kn_fm))
                                / (math.log10(1.0 / kn_cont) - math.log10(1.0 / kn_fm)))


def box_panels(lx, ly, lz, com):
    """Six faces: (normal, area, arm from centre of mass)."""
    out = []
    for n, A, c in (((1, 0, 0), ly * lz, (lx / 2, 0, 0)), ((-1, 0, 0), ly * lz, (-lx / 2, 0, 0)),
                    ((0, 1, 0), lx * lz, (0, ly / 2, 0)), ((0, -1, 0), lx * lz, (0, -ly / 2, 0)),
                    ((0, 0, 1), lx * ly, (0, 0, lz / 2)), ((0, 0, -1), lx * ly, (0, 0, -lz / 2))):
        out.append((tuple(float(x) for x in n), float(A), (c[0] - com[0], c[1] - com[1], c[2] - com[2])))
    return out


def aero_force_torque(panels, u_b, V, rho, T, M_molar, Tw, sn, st, wfm, kappa=1.4):
    """Force and torque (body frame) on a set of flat panels.
    u_b : unit vector of the body's velocity relative to the air, body frame.
    Returns (Fx,Fy,Fz, Tx,Ty,Tz)."""
    q = 0.5 * rho * V * V
    Rs = 8314.462618 / M_molar
    S = V / math.sqrt(2.0 * Rs * T)
    Tr = Tw / T
    ux, uy, uz = u_b
    fx = fy = fz = tx = ty = tz = 0.0
    if wfm < 1.0:
        Mach = S / math.sqrt(0.5 * kappa)
        cp0 = newton_cp0(Mach, kappa)
    for n, A, c in panels:
        cg = n[0] * ux + n[1] * uy + n[2] * uz          # >0 windward
        s2 = 1.0 - cg * cg
        sin_t = math.sqrt(s2) if s2 > 0 else 0.0
        cp, cf = fm_coeffs(S * cg, S, sin_t, Tr, sn, st)
        if wfm < 1.0:
            cpc = cp0 * (cg * cg + s2 / (Mach * Mach * kappa)) if cg > 0 else cp
            cp = wfm * cp + (1 - wfm) * cpc
            cf = wfm * cf
        # pressure pushes along -n ; shear along tangential component of the flow (-u)
        px = -n[0] * cp
        py = -n[1] * cp
        pz = -n[2] * cp
        if sin_t > 1e-12:
            k = cf / sin_t
            px += (-ux + n[0] * cg) * k
            py += (-uy + n[1] * cg) * k
            pz += (-uz + n[2] * cg) * k
        qa = q * A
        px *= qa; py *= qa; pz *= qa
        fx += px; fy += py; fz += pz
        tx += c[1] * pz - c[2] * py
        ty += c[2] * px - c[0] * pz
        tz += c[0] * py - c[1] * px
    return fx, fy, fz, tx, ty, tz


def projected_area(panels, u_b):
    """Area projected on the plane normal to the flow (front of the box seen by the incoming gas)."""
    a = 0.0
    for n, A, _c in panels:
        cg = n[0] * u_b[0] + n[1] * u_b[1] + n[2] * u_b[2]
        if cg > 0:
            a += A * cg
    return a


def knudsen(rho, M_molar, L):
    """Global Knudsen number: lambda = m / (sqrt(2) pi d^2 rho)  (RESTderivative.pas)."""
    from .consts import D_AVG, NA
    m = M_molar / (NA * 1e3)
    lam = m / (math.sqrt(2.0) * math.pi * D_AVG * D_AVG * max(rho, 1e-30))
    return lam / L
