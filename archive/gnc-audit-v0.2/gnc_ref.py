#!/usr/bin/env python3
"""
gnc_ref.py — GNC Sizing Tool, Reference Implementation v0.2 (audited)

This file is the SINGLE SOURCE OF TRUTH for the audited equation set.
The web app must reproduce these numbers; test-vectors.json is generated
from here and checked into CI.

Deliberate design rules:
  * every symbol has one unit, declared once (see UNITS below)
  * every stage is a pure function: (inputs) -> outputs, no hidden state
  * no magic constants: any empirically-calibrated coefficient is a named
    input with a stated provenance and a stated calibration step
  * results that v1 fabricated are now either derived or explicitly flagged
    as "requires Phase-1 measurement"

Run:  python3 gnc_ref.py            # self-test + print summary
      python3 gnc_ref.py --emit     # write test-vectors.json
"""

from __future__ import annotations

import json
import math
import sys
from typing import Any

# ─────────────────────────────────────────────────────────────────────────────
# 0. CONSTANTS  (US Standard Atmosphere 1976 / ISO 2533)
# ─────────────────────────────────────────────────────────────────────────────
G0 = 9.80665          # m/s^2   standard gravity
R_SPEC = 287.05287    # J/(kg K) SPECIFIC gas constant of dry air  (NOT 8.314)
GAMMA = 1.4           # -       ratio of specific heats, air
T0 = 288.15           # K       sea-level temperature
P0 = 101325.0         # Pa      sea-level pressure
RHO0 = 1.225          # kg/m^3  sea-level density
LAPSE = 0.0065        # K/m     tropospheric lapse rate
H_TROP = 11000.0      # m       tropopause
T_TROP = 216.65       # K       isothermal layer temperature

# Troposphere exponent  g0/(R*L) = 5.25588...
EXP_P = G0 / (R_SPEC * LAPSE)
EXP_RHO = EXP_P - 1.0

# Structural check: if someone "fixes" R_SPEC to 8.314 these fail loudly.
assert 5.20 < EXP_P < 5.31, f"troposphere pressure exponent is {EXP_P}, expected ~5.256"
assert 4.20 < EXP_RHO < 4.31, f"troposphere density exponent is {EXP_RHO}, expected ~4.256"


# ─────────────────────────────────────────────────────────────────────────────
# 1. ISA ATMOSPHERE
#    0 <= h <= 11 km : T = T0 - L h ,  p = p0 (T/T0)^(g0/RL)
#    h >  11 km      : T = 216.65 K  ,  p = p11 exp(-g0 (h-11k)/(R T))
# ─────────────────────────────────────────────────────────────────────────────
def isa(h: float) -> dict[str, float]:
    if h < 0:
        raise ValueError("altitude below sea level is outside model validity")
    if h <= H_TROP:
        T = T0 - LAPSE * h
        p = P0 * (T / T0) ** EXP_P
        rho = RHO0 * (T / T0) ** EXP_RHO
        layer = "troposphere"
    else:
        T = T_TROP
        p11 = P0 * (T_TROP / T0) ** EXP_P
        rho11 = RHO0 * (T_TROP / T0) ** EXP_RHO
        p = p11 * math.exp(-G0 * (h - H_TROP) / (R_SPEC * T))
        rho = rho11 * math.exp(-G0 * (h - H_TROP) / (R_SPEC * T))
        layer = "lower stratosphere"
    a = math.sqrt(GAMMA * R_SPEC * T)          # speed of sound, m/s
    return {"T": T, "p": p, "rho": rho, "a": a, "layer": layer}


# ─────────────────────────────────────────────────────────────────────────────
# 2. MASS PROPERTIES
# ─────────────────────────────────────────────────────────────────────────────
def mass_props(v: dict) -> dict[str, float]:
    f = v["burn_fraction"] / 100.0
    m_mid = v["mass"] * (1.0 - 0.5 * f)        # mid-burn estimate
    m_end = v["mass"] * (1.0 - f)              # burnout
    # static margin in calibers; POSITIVE = stable = AC behind CG
    SM = (v["x_ac"] - v["x_cg"]) / v["L_ref"]
    M_T = v["thrust"] * v["thrust_offset"]     # thrust misalignment moment, N m
    return {"m_mid": m_mid, "m_burnout": m_end, "SM_cal": SM, "M_thrust": M_T}


# ─────────────────────────────────────────────────────────────────────────────
# 3. AERODYNAMICS  (linear coefficient model, body axes)
# ─────────────────────────────────────────────────────────────────────────────
def aero(v: dict, aero_c: dict, q: float, m: float) -> dict[str, float]:
    al = math.radians(v["alpha_deg"])
    C_N = aero_c["C_N_alpha"] * al                      # + C_N_delta*delta if present
    C_m = aero_c["C_m0"] + aero_c["C_m_alpha"] * al
    F_A = q * v["S_ref"] * aero_c["C_A"]
    F_N = q * v["S_ref"] * C_N
    M_p = q * v["S_ref"] * v["L_ref"] * C_m
    n_max = q * v["S_ref"] * aero_c["C_N_max"] / (m * G0)
    return {"alpha_rad": al, "C_N": C_N, "C_m": C_m,
            "F_A": F_A, "F_N": F_N, "M_pitch": M_p, "n_max_g": n_max}


# ─────────────────────────────────────────────────────────────────────────────
# 4. GUIDANCE  (Zarchan: PN / APN / OGL)
#    ZEM = R*lam_dot*t_go + 0.5*a_T*t_go^2
#    a_OGL = N*ZEM/t_go^2  ==  N*Vc*lam_dot + (N/2)*a_T   (identity, tested)
# ─────────────────────────────────────────────────────────────────────────────
def guidance(g: dict) -> dict[str, float]:
    R, Vc = g["range"], g["closing_velocity"]
    tgo = R / Vc
    lam_dot = math.radians(g["los_rate_deg_s"])
    N, aT = g["nav_ratio"], g["target_accel"]
    a_pn = N * Vc * lam_dot
    a_apn = a_pn + 0.5 * N * aT
    ZEM = R * lam_dot * tgo + 0.5 * aT * tgo ** 2
    a_ogl = N * ZEM / tgo ** 2
    a_sel = {"PN": a_pn, "APN": a_apn, "OGL": a_ogl}[g["law"]]
    return {"t_go": tgo, "lam_dot_rad_s": lam_dot, "ZEM": ZEM,
            "a_PN": a_pn, "a_APN": a_apn, "a_OGL": a_ogl,
            "a_cmd_selected": a_sel,
            "a_cmd_clamped": max(-g["ac_limit"], min(g["ac_limit"], a_sel))}


# ─────────────────────────────────────────────────────────────────────────────
# 5. AUTOPILOT  (short-period + rate/accel loop closure)
# ─────────────────────────────────────────────────────────────────────────────
def autopilot(v: dict, aero_c: dict, q: float, m: float, SM: float,
              zeta: float = 0.7) -> dict[str, float]:
    Iyy, S, L = v["I_yy"], v["S_ref"], v["L_ref"]
    wn = math.sqrt(q * S * L * abs(aero_c["C_m_alpha"]) / Iyy)   # rad/s
    BW = 1.5 * wn                                                # design rule
    K_q = 2 * zeta * wn * Iyy / (q * S * L * abs(aero_c["C_m_delta"]))  # s
    K_a = m / (q * S * aero_c["C_N_alpha"])                       # rad per (m/s^2)
    return {"omega_n": wn, "BW_req": BW, "K_q": K_q, "K_a": K_a,
            "loop": "3-loop (stability augmentation)" if SM < 0 else "2-loop",
            "gain_scheduling_required": True}


# ─────────────────────────────────────────────────────────────────────────────
# 6. CONTROL MIXING
#    '+' : axis-dedicated fins.  'X' : 1/sqrt(2) projection.
#    Convention: positive delta_roll = positive roll moment on every fin.
# ─────────────────────────────────────────────────────────────────────────────
def mixing(cfg: str, dp: float, dy: float, dr: float, dmax: float) -> dict[str, Any]:
    if cfg == "cruciform_plus":
        d = [dp + dr, dy + dr, -dp + dr, -dy + dr]
    elif cfg == "x_config":
        s = 1.0 / math.sqrt(2.0)
        d = [s * (dp + dy) + dr, s * (dp - dy) + dr,
             s * (-dp - dy) + dr, s * (-dp + dy) + dr]
    else:
        raise ValueError(f"unknown fin configuration: {cfg}")
    return {"d1": d[0], "d2": d[1], "d3": d[2], "d4": d[3],
            "clipped": [max(-dmax, min(dmax, x)) for x in d]}


# ─────────────────────────────────────────────────────────────────────────────
# 7. EKF INITIALISATION
#    nominal state 16-dim, covariance on the 15-dim ERROR state
#    (position 3, velocity 3, attitude 3, gyro bias 3, accel bias 3)
# ─────────────────────────────────────────────────────────────────────────────
def ekf_init(n: dict) -> dict[str, Any]:
    f = n["f_autopilot"]
    sig_th_step = n["gyro_arw_deg_sqrthr"] / math.sqrt(3600.0 * f)   # deg/step
    sig_v_step = n["accel_vrw_m_s_sqrthr"] / math.sqrt(3600.0 * f)   # m/s/step
    P0 = ([n["gps_pos_sigma"] ** 2] * 3 + [n["gps_vel_sigma"] ** 2] * 3
          + [n["att_sigma_deg"] ** 2] * 3
          + [n["gyro_bias_sigma_deg_s"] ** 2] * 3
          + [n["accel_bias_sigma_m_s2"] ** 2] * 3)
    assert len(P0) == 15
    return {"n_states": 16, "n_error_states": len(P0), "P0_diag": P0,
            "sigma_theta_step_deg": sig_th_step,
            "sigma_v_step_m_s": sig_v_step}


# ─────────────────────────────────────────────────────────────────────────────
# 8. PERFORMANCE / MISS BUDGET
#    CEP = 1.1774 * sigma_miss   (circular 2-D Gaussian: sqrt(2 ln 2))
#    LOS term: sigma_miss = kappa*N*Vc*sigma_lam*t_go^2.
#    kappa is a PLACEHOLDER, not a literature value. 1/3 is not the classical
#    coefficient: that is K_FN ~ 0.56 in the sqrt(T*Phi) normalisation, a
#    different quantity (paper section 6.1). Calibrate by Monte Carlo before use.
# ─────────────────────────────────────────────────────────────────────────────
KAPPA_PLACEHOLDER = 1.0 / 3.0   # arbitrary regression value; NOT the classical coefficient


def performance(g_in: dict, gd: dict, aero_r: dict, perf: dict, n: dict) -> dict[str, Any]:
    kappa = perf["kappa_los"]
    Vc, N, tgo = g_in["closing_velocity"], g_in["nav_ratio"], gd["t_go"]
    sig_lam = math.radians(perf["los_rate_noise_deg_s"])
    s_nav = n["gps_pos_sigma"]
    s_los = kappa * N * Vc * sig_lam * tgo ** 2
    s_tot = math.hypot(s_nav, s_los)
    cep = math.sqrt(2 * math.log(2)) * s_tot
    n_cmd_g = gd["a_cmd_clamped"] / G0
    return {"sigma_miss_nav_m": s_nav, "sigma_miss_los_m": s_los,
            "sigma_miss_total_m": s_tot, "CEP_m": cep,
            "n_cmd_g": n_cmd_g,
            "saturated": aero_r["n_max_g"] < n_cmd_g,
            "kappa_los_used": kappa,
            "kappa_status": ("UNVALIDATED - placeholder default, not a literature value; "
                             "calibrate by Monte Carlo (Phase 1)")}


# ─────────────────────────────────────────────────────────────────────────────
# ORCHESTRATOR
# ─────────────────────────────────────────────────────────────────────────────
def run(case: dict) -> dict[str, Any]:
    v, aero_c = case["vehicle"], case["aero"]
    atm = isa(v["altitude"])
    V = v["velocity"]
    M = V / atm["a"]
    q = 0.5 * atm["rho"] * V ** 2

    mp = mass_props(v)
    ar = aero(v, aero_c, q, mp["m_mid"])
    gd = guidance(case["guidance"])
    ap = autopilot(v, aero_c, q, mp["m_mid"], mp["SM_cal"])
    mx = mixing(v["fin_config"], v["dp_deg"], v["dy_deg"], v["dr_deg"], v["delta_max"])
    tau = v["tau_act"]
    ek = ekf_init(case["nav"])
    pf = performance(case["guidance"], gd, ar, case["perf"], case["nav"])

    return {
        "atmosphere": {**atm, "M": M, "q": q},
        "mass": mp,
        "aero": ar,
        "guidance": gd,
        "autopilot": ap,
        "mixing": mx,
        "actuator": {"bandwidth_rad_s": 1.0 / tau,
                     "phase_lag_at_BW_deg": -math.degrees(math.atan(ap["BW_req"] * tau))},
        "ekf": ek,
        "performance": pf,
    }


# ─────────────────────────────────────────────────────────────────────────────
# CASES
# ─────────────────────────────────────────────────────────────────────────────
def base() -> dict:
    return {
        "vehicle": {
            "mass": 200.0, "burn_fraction": 40.0, "x_cg": 1.20, "x_ac": 1.35,
            "L_ref": 0.15, "S_ref": 0.0177, "I_yy": 35.0,
            "thrust": 8000.0, "thrust_offset": 0.002,
            "altitude": 5000.0, "velocity": 500.0, "alpha_deg": 5.0,
            "tau_act": 0.015, "delta_max": 20.0,
            "fin_config": "cruciform_plus",
            "dp_deg": 5.0, "dy_deg": 0.0, "dr_deg": 2.0,
        },
        "aero": {"C_A": 0.35, "C_N_alpha": 12.5, "C_N_max": 20.0,
                 "C_m0": 0.0, "C_m_alpha": -8.5, "C_m_delta": -3.2},
        "guidance": {"range": 5000.0, "closing_velocity": 600.0,
                     "los_rate_deg_s": 1.5, "nav_ratio": 4.0,
                     "target_accel": 30.0, "ac_limit": 200.0, "law": "APN"},
        "nav": {"gps_pos_sigma": 5.0, "gps_vel_sigma": 0.1, "gps_rate": 10.0,
                "gyro_arw_deg_sqrthr": 0.1, "accel_vrw_m_s_sqrthr": 0.02,
                "att_sigma_deg": 5.0, "gyro_bias_sigma_deg_s": 0.05,
                "accel_bias_sigma_m_s2": 0.01, "f_autopilot": 500.0},
        # placeholder, deliberately not attributed to any source: see KAPPA_NOTE
        "perf": {"kappa_los": KAPPA_PLACEHOLDER, "los_rate_noise_deg_s": 0.05},
    }


def case_nominal():
    c = base(); c["id"] = "nominal_default"; return c


def case_stratosphere():
    c = base(); c["id"] = "stratosphere_15km"
    c["vehicle"]["altitude"] = 15000.0
    c["vehicle"]["velocity"] = 800.0
    return c


def case_supersonic_low():
    c = base(); c["id"] = "supersonic_low_alt"
    c["vehicle"]["altitude"] = 1000.0
    c["vehicle"]["velocity"] = 700.0
    return c


def case_unstable():
    c = base(); c["id"] = "unstable_negative_SM"
    c["vehicle"]["x_cg"] = 1.50      # CG BEHIND AC -> SM < 0
    c["vehicle"]["x_ac"] = 1.35
    return c


def case_saturated():
    c = base(); c["id"] = "accel_saturated"
    c["vehicle"]["altitude"] = 15000.0
    c["guidance"]["ac_limit"] = 400.0
    c["guidance"]["los_rate_deg_s"] = 3.0
    c["guidance"]["target_accel"] = 80.0
    return c


def case_quiet():
    c = base(); c["id"] = "zero_los_rate"
    c["guidance"]["los_rate_deg_s"] = 0.0
    c["guidance"]["target_accel"] = 0.0
    c["vehicle"]["alpha_deg"] = 0.0
    return c


CASES = [case_nominal(), case_stratosphere(), case_supersonic_low(),
         case_unstable(), case_saturated(), case_quiet()]

MIX_CASES = [
    {"id": "mix_plus_pure_pitch", "config": "cruciform_plus", "dp": 5.0, "dy": 0.0, "dr": 0.0},
    {"id": "mix_plus_pure_yaw",   "config": "cruciform_plus", "dp": 0.0, "dy": 5.0, "dr": 0.0},
    {"id": "mix_plus_pure_roll",  "config": "cruciform_plus", "dp": 0.0, "dy": 0.0, "dr": 2.0},
    {"id": "mix_plus_combined",   "config": "cruciform_plus", "dp": 5.0, "dy": 0.0, "dr": 2.0},
    {"id": "mix_x_pure_pitch",    "config": "x_config",       "dp": 5.0, "dy": 0.0, "dr": 0.0},
    {"id": "mix_x_pure_roll",     "config": "x_config",       "dp": 0.0, "dy": 0.0, "dr": 2.0},
    {"id": "mix_x_clipped",       "config": "x_config",       "dp": 40.0, "dy": 0.0, "dr": 0.0},
]

EQUATIONS = {
    "atmosphere.T": "T = T0 - L*h   (h <= 11 km)",
    "atmosphere.p": "p = p0*(T/T0)^(g0/(R_spec*L))",
    "atmosphere.rho": "rho = rho0*(T/T0)^(g0/(R_spec*L) - 1)",
    "atmosphere.rho_strat": "rho = rho11*exp(-g0*(h-11km)/(R_spec*T))",
    "atmosphere.a": "a = sqrt(gamma*R_spec*T)",
    "atmosphere.M": "M = V/a",
    "atmosphere.q": "q = 0.5*rho*V^2",
    "mass.SM": "SM[cal] = (x_AC - x_CG)/L_ref",
    "mass.m_mid": "m_mid = m0*(1 - 0.5*f_burn)",
    "mass.M_thrust": "M_T = T*r_T",
    "aero.C_N": "C_N = C_N_alpha*alpha",
    "aero.C_m": "C_m = C_m0 + C_m_alpha*alpha",
    "aero.F_A": "F_A = q*S*C_A",
    "aero.F_N": "F_N = q*S*C_N",
    "aero.M_pitch": "M = q*S*L*C_m",
    "aero.n_max": "n_max = q*S*C_N_max/(m*g0)",
    "guidance.t_go": "t_go = R/Vc",
    "guidance.PN": "a_PN = N*Vc*lam_dot",
    "guidance.APN": "a_APN = N*Vc*lam_dot + (N/2)*a_T",
    "guidance.ZEM": "ZEM = R*lam_dot*t_go + 0.5*a_T*t_go^2",
    "guidance.OGL": "a_OGL = N*ZEM/t_go^2",
    "autopilot.omega_n": "omega_n = sqrt(q*S*L*|C_m_alpha|/I_yy)",
    "autopilot.BW": "BW_req = 1.5*omega_n",
    "autopilot.K_q": "K_q = 2*zeta*omega_n*I_yy/(q*S*L*|C_m_delta|)",
    "autopilot.K_a": "K_a = m/(q*S*C_N_alpha)",
    "mixing.plus": "d1=dp+dr; d2=dy+dr; d3=-dp+dr; d4=-dy+dr",
    "mixing.x": "d1=(dp+dy)/sqrt2+dr; d2=(dp-dy)/sqrt2+dr; d3=(-dp-dy)/sqrt2+dr; d4=(-dp+dy)/sqrt2+dr",
    "actuator.bw": "omega_act = 1/tau_act",
    "actuator.phase": "phi = -atan(BW_req*tau_act)",
    "ekf.ARW": "sigma_theta_step = ARW/sqrt(3600*f_ap)",
    "ekf.VRW": "sigma_v_step = VRW/sqrt(3600*f_ap)",
    "ekf.P0": "P0 = diag(sig_pos^2 x3, sig_vel^2 x3, sig_att^2 x3, sig_bg^2 x3, sig_ba^2 x3)",
    "perf.sigma_los": "sigma_miss_los = kappa*N*Vc*sigma_lam*t_go^2",
    "perf.sigma_tot": "sigma_miss = sqrt(sigma_nav^2 + sigma_miss_los^2)",
    "perf.CEP": "CEP = sqrt(2*ln2)*sigma_miss = 1.1774*sigma_miss",
}


def self_test() -> list[tuple[str, bool, str]]:
    checks = []

    def chk(name: str, cond: bool, detail: str = ""):
        checks.append((name, bool(cond), detail))

    # ISA against published table values (US Std Atm 1976)
    a0 = isa(0.0)
    chk("ISA T(0) = 288.15 K", abs(a0["T"] - 288.15) < 1e-9, f"{a0['T']:.4f}")
    chk("ISA rho(0) = 1.225", abs(a0["rho"] - 1.225) < 1e-9, f"{a0['rho']:.6f}")
    chk("ISA a(0) = 340.29 m/s", abs(a0["a"] - 340.294) < 0.01, f"{a0['a']:.3f}")
    a5 = isa(5000.0)
    chk("ISA rho(5km) ~ 0.7364", abs(a5["rho"] - 0.7364) < 2e-3, f"{a5['rho']:.5f}")
    chk("ISA rho decreases with h", a5["rho"] < a0["rho"])
    a11 = isa(11000.0)
    chk("ISA rho(11km) ~ 0.3639", abs(a11["rho"] - 0.3639) < 2e-3, f"{a11['rho']:.5f}")
    a15 = isa(15000.0)
    chk("ISA rho(15km) ~ 0.1948", abs(a15["rho"] - 0.1948) < 5e-3, f"{a15['rho']:.5f}")
    chk("ISO layer temperature constant", abs(a15["T"] - 216.65) < 1e-9)

    # guidance identity: OGL == APN
    g = guidance({"range": 5000.0, "closing_velocity": 600.0, "los_rate_deg_s": 1.5,
                  "nav_ratio": 4.0, "target_accel": 30.0, "ac_limit": 1e9, "law": "OGL"})
    rel = abs(g["a_OGL"] - g["a_APN"]) / abs(g["a_APN"])
    chk("OGL == APN identity (rel < 1e-12)", rel < 1e-12, f"{rel:.3e}")

    # mixing: pure pitch on '+' deflects only fins 1 and 3
    mp = mixing("cruciform_plus", 5.0, 0.0, 0.0, 20.0)
    chk("'+' pure pitch -> fins 2,4 = 0",
        mp["d2"] == 0.0 and mp["d4"] == 0.0, f"{mp}")
    mr = mixing("cruciform_plus", 0.0, 0.0, 2.0, 20.0)
    chk("'+' pure roll -> all fins equal",
        mr["d1"] == mr["d2"] == mr["d3"] == mr["d4"] == 2.0, f"{mr}")

    # static margin sign
    m1 = mass_props({"burn_fraction": 40.0, "mass": 200.0, "x_cg": 1.20,
                     "x_ac": 1.35, "L_ref": 0.15, "thrust": 8000.0,
                     "thrust_offset": 0.002})
    chk("AC aft of CG -> SM > 0 (stable)", m1["SM_cal"] > 0, f"{m1['SM_cal']:.3f} cal")
    m2 = mass_props({"burn_fraction": 40.0, "mass": 200.0, "x_cg": 1.50,
                     "x_ac": 1.35, "L_ref": 0.15, "thrust": 8000.0,
                     "thrust_offset": 0.002})
    chk("CG aft of AC -> SM < 0 (unstable)", m2["SM_cal"] < 0, f"{m2['SM_cal']:.3f} cal")

    # CEP constant
    chk("CEP/sigma = 1.1774", abs(math.sqrt(2 * math.log(2)) - 1.17741) < 1e-5)

    # EKF covariance dimension
    ek = ekf_init({"f_autopilot": 500.0, "gyro_arw_deg_sqrthr": 0.1,
                   "accel_vrw_m_s_sqrthr": 0.02, "gps_pos_sigma": 5.0,
                   "gps_vel_sigma": 0.1, "att_sigma_deg": 5.0,
                   "gyro_bias_sigma_deg_s": 0.05, "accel_bias_sigma_m_s2": 0.01})
    chk("EKF P0 has 15 error states", len(ek["P0_diag"]) == 15, f"{len(ek['P0_diag'])}")

    return checks


def emit() -> dict:
    out = {
        "schema": "gnc-test-vectors/1.0",
        "reference_implementation": "gnc_ref.py v0.2",
        "note": ("Generated by gnc_ref.py. The web app must reproduce every value "
                 "within the stated tolerance. Do not hand-edit."),
        "constants": {"G0": G0, "R_SPEC": R_SPEC, "GAMMA": GAMMA, "T0": T0,
                      "P0": P0, "RHO0": RHO0, "LAPSE": LAPSE, "H_TROP": H_TROP,
                      "EXP_P": EXP_P, "EXP_RHO": EXP_RHO},
        "tolerances": {"default_rel": 1e-9,
                       "rationale": "same equations, IEEE-754 doubles, both sides"},
        "sign_conventions": {
            "axes": "body: x forward, y right, z down (aeroballistic convention)",
            "alpha": "positive nose-up, radians internally, degrees at the API",
            "SM": "positive = stable = x_AC aft of x_CG, calibers",
            "delta_roll": "positive = positive roll moment on every fin",
            "phase_lag": "negative, degrees",
        },
        "equations": EQUATIONS,
        "cases": [],
        "mixing_cases": [],
    }
    for c in CASES:
        out["cases"].append({"id": c["id"], "inputs": {
            "vehicle": c["vehicle"], "aero": c["aero"], "guidance": c["guidance"],
            "nav": c["nav"], "perf": c["perf"]}, "expected": run(c)})
    for mc in MIX_CASES:
        out["mixing_cases"].append({
            "id": mc["id"], "inputs": mc,
            "expected": mixing(mc["config"], mc["dp"], mc["dy"], mc["dr"], 20.0)})
    return out


def main() -> int:
    checks = self_test()
    width = max(len(n) for n, _, _ in checks)
    failed = 0
    for name, ok, detail in checks:
        print(f"  {'PASS' if ok else 'FAIL'}  {name:<{width}}  {detail}")
        failed += 0 if ok else 1

    if "--emit" in sys.argv:
        payload = emit()
        with open("test-vectors.json", "w") as fh:
            json.dump(payload, fh, indent=2)
        print(f"\nwrote test-vectors.json  ({len(payload['cases'])} cases, "
              f"{len(payload['mixing_cases'])} mixing cases)")
    else:
        r = run(case_nominal())
        print("\n  nominal_default ──────────────────────────────────────────")
        print(f"  T={r['atmosphere']['T']:.2f} K   rho={r['atmosphere']['rho']:.5f} kg/m3"
              f"   a={r['atmosphere']['a']:.2f} m/s   M={r['atmosphere']['M']:.3f}")
        print(f"  q={r['atmosphere']['q']:.1f} Pa   SM={r['mass']['SM_cal']:.2f} cal"
              f"   F_N={r['aero']['F_N']:.0f} N   n_max={r['aero']['n_max_g']:.1f} g")
        print(f"  a_PN={r['guidance']['a_PN']:.1f}  a_APN={r['guidance']['a_APN']:.1f}"
              f"  a_OGL={r['guidance']['a_OGL']:.1f} m/s2")
        print(f"  omega_n={r['autopilot']['omega_n']:.3f} rad/s   K_q={r['autopilot']['K_q']:.4f}"
              f"   K_a={r['autopilot']['K_a']:.5f}   loop={r['autopilot']['loop']}")
        print(f"  CEP={r['performance']['CEP_m']:.1f} m  "
              f"(nav {r['performance']['sigma_miss_nav_m']:.1f} / "
              f"los {r['performance']['sigma_miss_los_m']:.1f})")
    print(f"\n  {len(checks) - failed}/{len(checks)} self-tests passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
