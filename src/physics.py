"""Shared physical constants, ISA/NCEP atmosphere, compressible airspeed conversions,
and Boeing 777-200ER (9M-MRO, Trent 892) aerodynamic/structural parameters.
"""

from __future__ import annotations

import json
import math
import pathlib
from dataclasses import dataclass
from typing import Callable

import numpy as np

# Universal & Earth constants
G0 = 9.80665            # m/s^2
R_AIR = 287.05287       # J/(kg*K)
GAMMA_AIR = 1.4
T0_ISA = 288.15         # K
P0_ISA = 101325.0       # Pa
RHO0_ISA = 1.225        # kg/m^3
A0_ISA = math.sqrt(GAMMA_AIR * R_AIR * T0_ISA)  # 340.294 m/s
LAPSE_TROP = -0.0065    # K/m
H_TROP = 11000.0        # m
T_TROP = 216.65         # K
P_TROP = 22632.06       # Pa

FT_TO_M = 0.3048
M_TO_FT = 1.0 / FT_TO_M
KT_TO_MS = 0.5144444444444445
MS_TO_KT = 1.0 / KT_TO_MS
NM_TO_M = 1852.0
M_TO_NM = 1.0 / NM_TO_M


@dataclass(frozen=True)
class AircraftParams:
    """Boeing 777-200ER (9M-MRO, Rolls-Royce Trent 892) physical & aerodynamic parameters."""

    # Geometry
    wing_area_m2: float = 427.8
    wingspan_m: float = 60.93
    mac_m: float = 7.60
    wing_sweep_deg: float = 31.6
    thickness_ratio: float = 0.105
    kappa_a: float = 0.95  # Supercritical airfoil Korn technology factor

    # Mass & moments of inertia (post-fuel-exhaustion 9M-MRO, ZFW=174,369 kg + unusable)
    mass_kg: float = 174700.0
    ixx_kgm2: float = 1.55e7
    iyy_kgm2: float = 2.45e7
    izz_kgm2: float = 3.80e7

    # Clean drag polar
    cd0_clean: float = 0.0170
    oswald_e: float = 0.80

    # Dual windmilling Trent 892 (d_fan = 2.794 m -> 2*A_fan = 12.262 m^2)
    fan_diameter_m: float = 2.794
    cd_wm_inlet: float = 0.13
    n_windmilling_engines: int = 2

    # Ram Air Turbine (d_RAT = 0.80 m -> A_RAT = 0.503 m^2)
    rat_diameter_m: float = 0.80
    cd_rat_disk: float = 0.75
    rat_deployed: bool = True

    # Lift & structural envelopes
    cl_max_clean: float = 1.35
    cl_min: float = -0.60
    vmo_kt_cas: float = 330.0
    mmo: float = 0.87
    vd_kt_cas: float = 385.0
    md: float = 0.94
    n_limit_pos: float = 2.5
    n_ult_pos: float = 3.75
    n_ult_neg: float = -1.5
    q_breakup_pa: float = 0.5 * RHO0_ISA * (220.0 ** 2)  # ~29,645 Pa (~428 kt EAS)
    m_breakup: float = 0.98

    @property
    def aspect_ratio(self) -> float:
        return (self.wingspan_m ** 2) / self.wing_area_m2

    @property
    def k_induced(self) -> float:
        return 1.0 / (math.pi * self.aspect_ratio * self.oswald_e)

    @property
    def delta_cd_wm(self) -> float:
        a_fan = math.pi * (0.5 * self.fan_diameter_m) ** 2
        return (self.n_windmilling_engines * a_fan / self.wing_area_m2) * self.cd_wm_inlet

    @property
    def delta_cd_rat(self) -> float:
        if not self.rat_deployed:
            return 0.0
        a_rat = math.pi * (0.5 * self.rat_diameter_m) ** 2
        return (a_rat / self.wing_area_m2) * self.cd_rat_disk

    @property
    def cd0_total(self) -> float:
        return self.cd0_clean + self.delta_cd_wm + self.delta_cd_rat

    @property
    def ld_max_subsonic(self) -> float:
        return 1.0 / (2.0 * math.sqrt(self.cd0_total * self.k_induced))

    @property
    def cl_best_glide(self) -> float:
        return math.sqrt(self.cd0_total / self.k_induced)

    def m_drag_divergence(self, cl: float) -> float:
        cos_l = math.cos(math.radians(self.wing_sweep_deg))
        return self.kappa_a / cos_l - self.thickness_ratio / (cos_l ** 2) - abs(cl) / (10.0 * (cos_l ** 3))

    def wave_drag(self, cl: float, mach: float) -> float:
        # Lock's 4th-power compressibility drag rise above M_crit = M_dd - 0.108
        m_dd = self.m_drag_divergence(cl)
        # Calibrate M_dd so cruise B777 (CL=0.45) has M_dd ~ 0.855 (supercritical)
        # Direct Korn relation with sweep gives slightly higher M_dd; cap at 0.89 for realism
        m_dd = min(max(m_dd, 0.78), 0.89)
        m_crit = m_dd - 0.108
        if mach <= m_crit:
            return 0.0
        return 20.0 * ((mach - m_crit) ** 4)

    def drag_coeff(self, cl: float, mach: float = 0.0, include_wave: bool = True) -> float:
        cd = self.cd0_total + self.k_induced * (cl ** 2)
        if include_wave and mach > 0.5:
            cd += self.wave_drag(cl, mach)
        return cd


def isa_atmosphere(h_m: float) -> tuple[float, float, float, float]:
    """1976 US Standard Atmosphere up to 20 km. Returns (T_K, P_Pa, rho_kgm3, a_ms)."""
    h = max(0.0, float(h_m))
    if h <= H_TROP:
        temp = T0_ISA + LAPSE_TROP * h
        pres = P0_ISA * (temp / T0_ISA) ** (-G0 / (LAPSE_TROP * R_AIR))
    else:
        temp = T_TROP
        pres = P_TROP * math.exp(-G0 * (h - H_TROP) / (R_AIR * T_TROP))
    rho = pres / (R_AIR * temp)
    a = math.sqrt(GAMMA_AIR * R_AIR * temp)
    return temp, pres, rho, a


def tas_to_cas(v_tas: float, h_m: float, atmo_fn: Callable[[float], tuple[float, float, float, float]] = isa_atmosphere) -> float:
    """Exact isentropic compressible conversion from TAS (m/s) to CAS (m/s)."""
    _, pres, _, a = atmo_fn(h_m)
    mach = max(0.0, v_tas / a)
    # Impact pressure qc = P * ((1 + 0.2*M^2)^3.5 - 1)
    qc = pres * ((1.0 + 0.2 * mach * mach) ** 3.5 - 1.0)
    # Invert at sea level ISA
    term = (qc / P0_ISA + 1.0) ** (2.0 / 7.0) - 1.0
    return A0_ISA * math.sqrt(5.0 * max(0.0, term))


def cas_to_tas(v_cas: float, h_m: float, atmo_fn: Callable[[float], tuple[float, float, float, float]] = isa_atmosphere) -> float:
    """Exact isentropic compressible conversion from CAS (m/s) to TAS (m/s)."""
    _, pres, _, a = atmo_fn(h_m)
    m_sl = max(0.0, v_cas / A0_ISA)
    qc = P0_ISA * ((1.0 + 0.2 * m_sl * m_sl) ** 3.5 - 1.0)
    term = (qc / pres + 1.0) ** (2.0 / 7.0) - 1.0
    mach = math.sqrt(5.0 * max(0.0, term))
    return mach * a


def best_glide_tas(
    h_m: float,
    params: AircraftParams,
    bank_rad: float = 0.0,
    wind_along_ms: float = 0.0,
    atmo_fn: Callable[[float], tuple[float, float, float, float]] = isa_atmosphere,
) -> float:
    """Optimal TAS (m/s) maximizing ground distance per unit altitude lost.

    In still air (wind_along_ms == 0), this is V_bg = sqrt(2*m*g/(rho*S*cos(phi)) * sqrt(k/cd0)).
    In headwind (wind_along_ms < 0), flying faster improves ground range; in tailwind (wind_along_ms > 0),
    flying slightly slower (toward minimum sink speed V_ms = 3^(-1/4) * V_bg) maximizes time in tailwind!
    """
    _, _, rho, a = atmo_fn(h_m)
    cos_phi = max(0.1, math.cos(bank_rad))
    w_n = params.mass_kg * G0 / cos_phi
    v_stall = math.sqrt(2.0 * w_n / (rho * params.wing_area_m2 * params.cl_max_clean))
    v_bg = math.sqrt(2.0 * w_n / (rho * params.wing_area_m2 * params.cl_best_glide))

    # Enforce structural Vmo/Mmo envelope
    v_max_env = min(cas_to_tas(params.vmo_kt_cas * KT_TO_MS, h_m, atmo_fn), params.mmo * a)
    v_min_env = 1.15 * v_stall  # 15% stall margin

    if abs(wind_along_ms) < 0.5:
        return min(max(v_bg, v_min_env), v_max_env)

    # Maximize ground_speed / sink_rate = (V + W) / (D*V / (m*g)) = m*g*(V + W) / (D*V)
    # 1D golden-section search on [v_min_env, v_max_env]
    lo = v_min_env
    hi = max(lo + 1.0, min(v_max_env, 1.45 * v_bg))

    def obj(v: float) -> float:
        q = 0.5 * rho * v * v
        cl = w_n / (q * params.wing_area_m2)
        cd = params.drag_coeff(cl, mach=v / a, include_wave=True)
        drag = q * params.wing_area_m2 * cd
        sink = drag * v / (params.mass_kg * G0)
        return (v + wind_along_ms) / max(sink, 1e-6)

    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = hi - gr * (hi - lo)
    d = lo + gr * (hi - lo)
    fc, fd = obj(c), obj(d)
    for _ in range(28):
        if fc < fd:
            lo = c
            c, fc = d, fd
            d = lo + gr * (hi - lo)
            fd = obj(d)
        else:
            hi = d
            d, fd = c, fc
            c = hi - gr * (hi - lo)
            fc = obj(c)
    return 0.5 * (lo + hi)


class WindProfile:
    """Altitude-dependent horizontal wind (u_east, v_north) and vertical shear (du/dh, dv/dh)."""

    def __init__(
        self,
        h_grid_m: np.ndarray,
        u_ms: np.ndarray,
        v_ms: np.ndarray,
        t_k: np.ndarray | None = None,
        p_pa: np.ndarray | None = None,
        label: str = "custom",
    ):
        order = np.argsort(h_grid_m)
        self.h = np.asarray(h_grid_m, dtype=float)[order]
        self.u = np.asarray(u_ms, dtype=float)[order]
        self.v = np.asarray(v_ms, dtype=float)[order]
        self.t = np.asarray(t_k, dtype=float)[order] if t_k is not None else None
        self.p = np.asarray(p_pa, dtype=float)[order] if p_pa is not None else None
        self.label = label
        # Precompute vertical shear via central differences
        self.du_dh = np.gradient(self.u, self.h) if len(self.h) > 1 else np.zeros_like(self.u)
        self.dv_dh = np.gradient(self.v, self.h) if len(self.h) > 1 else np.zeros_like(self.v)

    @classmethod
    def still_air(cls) -> "WindProfile":
        return cls(np.array([0.0, 15000.0]), np.array([0.0, 0.0]), np.array([0.0, 0.0]), label="still_air")

    def wind_at(self, h_m: float) -> tuple[float, float]:
        u = float(np.interp(h_m, self.h, self.u))
        v = float(np.interp(h_m, self.h, self.v))
        return u, v

    def shear_at(self, h_m: float) -> tuple[float, float]:
        du = float(np.interp(h_m, self.h, self.du_dh))
        dv = float(np.interp(h_m, self.h, self.dv_dh))
        return du, dv

    def atmo_at(self, h_m: float) -> tuple[float, float, float, float]:
        """Return (T_K, P_Pa, rho, a) using NCEP profile if available, else ISA."""
        if self.t is None or self.p is None:
            return isa_atmosphere(h_m)
        h = max(0.0, float(h_m))
        temp = float(np.interp(h, self.h, self.t))
        # Log-linear interpolation for pressure
        log_p = float(np.interp(h, self.h, np.log(self.p)))
        pres = math.exp(log_p)
        rho = pres / (R_AIR * temp)
        a = math.sqrt(GAMMA_AIR * R_AIR * temp)
        return temp, pres, rho, a

    def rotated_and_scrambled(self, rng: np.random.Generator) -> "WindProfile":
        """Create a scrambled null wind profile: permute vertical levels and rotate azimuth randomly."""
        perm = rng.permutation(len(self.h))
        u_p = self.u[perm]
        v_p = self.v[perm]
        theta = rng.uniform(0.0, 2.0 * math.pi)
        c, s = math.cos(theta), math.sin(theta)
        u_rot = c * u_p - s * v_p
        v_rot = s * u_p + c * v_p
        return WindProfile(self.h.copy(), u_rot, v_rot, self.t, self.p, label=f"scrambled_{self.label}")


def load_ncep_profiles(json_path: pathlib.Path | None = None) -> dict:
    """Load cached NOAA PSL NCEP/NCAR Reanalysis 1 dataset for 2014-03-08 00:00 UTC."""
    if json_path is None:
        json_path = pathlib.Path(__file__).resolve().parent.parent / "data" / "ncep_20140308_00z.json"
    return json.loads(json_path.read_text(encoding="utf-8"))


def ncep_profile_at(dataset: dict, lat_deg: float, lon_deg: float) -> WindProfile:
    """Bilinearly interpolate an NCEP vertical profile (h, u, v, T, P) at (lat_deg, lon_deg)."""
    lats = np.array(dataset["lats_deg"], dtype=float)   # descending: -15 .. -45
    lons = np.array(dataset["lons_deg"], dtype=float)   # ascending: 75 .. 115
    levels_pa = np.array(dataset["levels_hpa"], dtype=float) * 100.0

    # Clamp to domain
    lat_c = float(np.clip(lat_deg, lats.min(), lats.max()))
    lon_c = float(np.clip(lon_deg, lons.min(), lons.max()))

    # Find enclosing indices (lats is descending)
    i0 = int(np.searchsorted(-lats, -lat_c))
    i0 = min(max(i0, 1), len(lats) - 1)
    i_hi, i_lo = i0 - 1, i0
    w_lat = (lat_c - lats[i_lo]) / (lats[i_hi] - lats[i_lo]) if lats[i_hi] != lats[i_lo] else 0.0

    j0 = int(np.searchsorted(lons, lon_c))
    j0 = min(max(j0, 1), len(lons) - 1)
    j_lo, j_hi = j0 - 1, j0
    w_lon = (lon_c - lons[j_lo]) / (lons[j_hi] - lons[j_lo]) if lons[j_hi] != lons[j_lo] else 0.0

    def interp_field(name: str) -> np.ndarray:
        arr = np.array(dataset["fields"][name], dtype=float)  # (nlev, nlat, nlon)
        v00 = arr[:, i_lo, j_lo]
        v01 = arr[:, i_lo, j_hi]
        v10 = arr[:, i_hi, j_lo]
        v11 = arr[:, i_hi, j_hi]
        return (1 - w_lat) * ((1 - w_lon) * v00 + w_lon * v01) + w_lat * ((1 - w_lon) * v10 + w_lon * v11)

    h_m = interp_field("hgt")
    u_ms = interp_field("uwnd")
    v_ms = interp_field("vwnd")
    t_k = interp_field("air")
    return WindProfile(h_m, u_ms, v_ms, t_k, levels_pa, label=f"NCEP_{lat_c:.1f}S_{lon_c:.1f}E")
