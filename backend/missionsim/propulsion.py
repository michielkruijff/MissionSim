"""Electric propulsion: conventional (stored propellant) and air-breathing, plus neutraliser models.

Neutraliser (cathode) models come from ETBSIM:
  hollow cathode - fixed voltage drop (ETBSim 'FixedCathVoltageDrop') + keeper/heater power
  FEAC           - field-emitter array cathode, Fowler-Nordheim I-V  I = a*n*V^2*exp(-b/V)
                   (Beadinit.pas FEACIV table, ETBCathode.pas fit from two (V,I) points)
"""
import math
from .consts import G0, QE, NA


def feac_fit(V1, I1, V2, I2, n=1):
    """ETBCathode.pas: Fowler-Nordheim constants (a per tip, b) from two measured I-V points."""
    x1, x2 = 1 / V1, 1 / V2
    y1, y2 = 2 * math.log(V1) - math.log(I1), 2 * math.log(V2) - math.log(I2)
    b = (y2 - y1) / (x2 - x1)
    a = math.exp((x1 * y2 - x2 * y1) / (x2 - x1)) / n
    return a, b


class Cathode:
    def __init__(self, cfg):
        self.model = str(cfg.get("model", "hollow")).lower()   # none | hollow | feac
        self.vdrop = float(cfg.get("voltage_drop_V", 20.0))
        self.keeper = float(cfg.get("keeper_power_W", 5.0))
        self.a = float(cfg.get("feac_a", 1e-9))
        self.b = float(cfg.get("feac_b", 600.0))
        self.n = float(cfg.get("feac_tips", 1e4))
        # FEACIV table as in Beadinit.pas: V = 5..500 V
        self.iv = [(0.0, 0.0)] + [(N * 5.0, self.a * self.n * (N * 5.0) ** 2 * math.exp(-self.b / (N * 5.0)))
                                  for N in range(1, 101)]

    def feac_voltage(self, I):
        """ETBMain.VfromIV: inverse lookup with linear interpolation / extrapolation."""
        iv = self.iv
        if I >= iv[-1][1]:
            (v0, i0), (v1, i1) = iv[-2], iv[-1]
            return v1 + (I - i1) * (v1 - v0) / max(i1 - i0, 1e-30)
        k = 1
        while I > iv[k][1]:
            k += 1
        (v0, i0), (v1, i1) = iv[k - 1], iv[k]
        return v0 + (I - i0) * (v1 - v0) / max(i1 - i0, 1e-30)

    def power(self, I):
        if self.model == "none" or I <= 0:
            return 0.0
        if self.model == "feac":
            return I * self.feac_voltage(I)
        return I * self.vdrop + self.keeper


class Thruster:
    def __init__(self, cfg):
        self.mode = str(cfg.get("mode", "conventional")).lower()     # none | conventional | airbreathing
        self.law = str(cfg.get("control_law", "off")).lower()
        self.axis_name = cfg.get("axis", "+x")
        self.thrust_max = float(cfg.get("thrust_N", 0.001))
        self.isp = float(cfg.get("isp_s", 1500.0))
        self.eff = float(cfg.get("efficiency", 0.5))
        self.collect = float(cfg.get("collection_efficiency", 0.4))
        self.intake_area = float(cfg.get("intake_area_m2", 0.0))     # 0 = projected front of the box
        self.ion_molar = float(cfg.get("ion_molar_mass", 131.293))   # Xe; air-breathing uses local M
        self.period = float(cfg.get("period_s", 600.0))
        self.duty = float(cfg.get("duty_cycle", 0.5))
        self.window = math.radians(float(cfg.get("arc_deg", 60.0)))
        self.power_limited = bool(cfg.get("power_limited", False))
        self.cathode = Cathode(cfg.get("cathode", {}))
        if self.mode == "none":
            self.law = "off"

    def available(self, rho, V, a_front):
        """Max thrust available now [N] and propellant mass flow at that thrust [kg/s]."""
        if self.mode == "airbreathing":
            area = self.intake_area if self.intake_area > 0 else a_front
            mdot_in = self.collect * rho * V * area          # collected gas inflow
            return mdot_in * G0 * self.isp, mdot_in
        return self.thrust_max, self.thrust_max / (G0 * self.isp)

    def command(self, t, t_avail, drag_along, nu, u_lat):
        """Commanded thrust [N] from the thrust control law."""
        law = self.law
        if law == "off" or t_avail <= 0:
            return 0.0
        if law == "constant":
            return t_avail
        if law == "drag_compensation":
            return max(0.0, min(t_avail, drag_along))
        if law == "intermittent":
            return t_avail if (t % self.period) < self.duty * self.period else 0.0
        if law in ("perigee", "apogee"):
            c = 0.0 if law == "perigee" else math.pi
            d = (nu - c + math.pi) % (2 * math.pi) - math.pi
            return t_avail if abs(d) <= 0.5 * self.window else 0.0
        raise ValueError(f"unknown thrust control law '{law}'")

    def electric_power(self, thrust, mdot, M_air):
        """Jet power / efficiency + neutraliser power. Beam current from singly-ionised mass flow."""
        if thrust <= 0:
            return 0.0, 0.0
        p_jet = thrust * G0 * self.isp / (2.0 * max(self.eff, 1e-3))
        molar = M_air if self.mode == "airbreathing" else self.ion_molar
        i_beam = mdot * QE * NA * 1e3 / molar
        return p_jet + self.cathode.power(i_beam), i_beam
