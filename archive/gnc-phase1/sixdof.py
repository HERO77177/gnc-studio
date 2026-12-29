#!/usr/bin/env python3
"""
sixdof.py — 6-DoF rigid-body engagement simulator + Monte Carlo + kappa calibration.

Purpose (Phase 1, gates O-1 / O-2): measure, rather than assert, how the
closed-form miss budget of `gnc_ref.py` compares with a real nonlinear
engagement that includes autopilot lag, actuator rate limits, saturation,
time-varying mass and a noisy seeker.

Frames
  inertial : NED, x downrange, y right, z DOWN, gravity = +g on z
  body     : x forward, y right, z down  (same as the audit document)
  quaternion q maps body -> inertial; omega is body rate.

Everything is vectorised over N Monte-Carlo runs; one numpy op touches all
trajectories, so 500 shots cost roughly the same as 5.

Run:  python3 sixdof.py --quick      # 50 runs, smoke test
      python3 sixdof.py             # full: 500 runs x 4 bandwidths + kappa fit
"""

from __future__ import annotations

import argparse
import json
import os
import math
from dataclasses import dataclass, asdict

import numpy as np

G0 = 9.80665
R_SPEC = 287.05287
GAMMA = 1.4
T0 = 288.15
RHO0 = 1.225
LAPSE = 0.0065
EXP_P = G0 / (R_SPEC * LAPSE)


# ─────────────────────────────────────────────────────────────────────────────
# ATMOSPHERE (vectorised, same equations as gnc_ref.py)
# ─────────────────────────────────────────────────────────────────────────────
def isa_rho_a(h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    h = np.clip(h, 0.0, 20000.0)
    T_trop = T0 - LAPSE * h
    rho_trop = RHO0 * (T_trop / T0) ** (EXP_P - 1.0)
    T_str = np.full_like(h, 216.65)
    rho11 = RHO0 * (216.65 / T0) ** (EXP_P - 1.0)
    rho_str = rho11 * np.exp(-G0 * (h - 11000.0) / (R_SPEC * 216.65))
    trop = h <= 11000.0
    T = np.where(trop, T_trop, T_str)
    rho = np.where(trop, rho_trop, rho_str)
    return rho, np.sqrt(GAMMA * R_SPEC * T)


# ─────────────────────────────────────────────────────────────────────────────
# CONFIG
# ─────────────────────────────────────────────────────────────────────────────
@dataclass
class Config:
    # vehicle (from aero-deck-REF-BF-202.json)
    mass: float = 75.0
    prop_fraction: float = 0.40
    mass_dynamics: bool = False      # F-12 fix: let the body actually lose propellant
    thrust: float = 8000.0
    isp: float = 220.0
    S_ref: float = 0.017671
    L_ref: float = 0.150
    I_yy: float = 24.0
    I_xx: float = 0.80
    roll_cmd_deg: float = 0.0        # constant roll command; 0 = channel idle
    fin_config: str = "cruciform_plus"
    delta_max_deg: float = 20.0
    delta_rate_max_deg: float = 200.0
    tau_act: float = 0.015
    # engagement
    h0: float = 5000.0
    v0: float = 500.0
    fpa0_deg: float = 3.0
    tgt_pos0: tuple = (5000.0, 250.0, -5000.0)
    tgt_vel0: tuple = (-180.0, 25.0, 0.0)
    tgt_acc: tuple = (0.0, 9.81, 0.0)       # 1.0 g lateral manoeuvre
    nav_ratio: float = 4.0
    a_max: float = 120.0
    law: str = "APN"
    sigma_los_deg_s: float = 0.05
    # control
    zeta: float = 0.70
    bw_scale: float = 1.0                  # multiplies K_q and K_acc
    # time
    t_end: float = 12.0
    dt: float = 0.002
    guid_div: int = 5                      # 100 Hz guidance at 500 Hz base
    step_accel: tuple = None               # autopilot step-test override, m/s^2
    # deterministic corner multipliers (sensitivity study, not a dispersion):
    # they shift the axis itself, so one run at 1.15 IS the +15 % corner. The
    # stochastic knobs in cfg.disp answer a different question and are kept
    # separate on purpose.
    cn_mult: float = 1.0
    mass_mult: float = 1.0
    iyy_mult: float = 1.0
    tau_mult: float = 1.0
    thrust_mult: float = 1.0
    # gain-schedule options; defaults keep every earlier result bit-identical
    gain_schedule: bool = False            # reschedule K_a and K_q on live qbar and Mach
    ki_mult: float = 1.0                   # multiplies the incidence-loop integral
    eta_ff: bool = False                   # divide the alpha inversion by the trim factor
    # dispersions (1 sigma, relative unless noted)
    disp: dict = None

    def __post_init__(self):
        if self.disp is None:
            self.disp = {"mass": 0.02, "cn": 0.10, "ca": 0.10, "thrust": 0.05,
                         "tau": 0.20, "gain": 0.10, "att_deg": 0.17,
                         "misalign_m": 0.0015}


# ─────────────────────────────────────────────────────────────────────────────
# DECK
# ─────────────────────────────────────────────────────────────────────────────
class Deck:
    def __init__(self, path: str = None):
        # resolve against this file, not the caller's cwd: make.sh calls the
        # simulator from gnc-phase3 and a relative path died there
        if path is None:
            path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "aero-deck-REF-BF-202.json")
        elif not os.path.isabs(path):
            local = os.path.join(os.path.dirname(os.path.abspath(__file__)), path)
            path = local if os.path.exists(local) else path
        with open(path) as fh:
            d = json.load(fh)
        rows = d["deck"]
        self.mach = np.array([r["M"] for r in rows])
        self.cn = np.array([r["C_N_alpha"] for r in rows])
        self.ca = np.array([r["C_A"] for r in rows])
        self.cma = np.array([r["C_m_alpha"] for r in rows])
        self.cmd = np.array([r["C_m_delta"] for r in rows])
        self.cnd = np.array([r["C_N_delta"] for r in rows])
        self.meta = d["provenance"]
        self.geometry = d.get("geometry", {})

    def at(self, m: np.ndarray) -> dict:
        m = np.clip(m, self.mach[0], self.mach[-1])
        return {"cn": np.interp(m, self.mach, self.cn),
                "ca": np.interp(m, self.mach, self.ca),
                "cma": np.interp(m, self.mach, self.cma),
                "cmd": np.abs(np.interp(m, self.mach, self.cmd)),
                "cnd": np.interp(m, self.mach, self.cnd)}


# ─────────────────────────────────────────────────────────────────────────────
# CONTROL MIXING (audit §3.6, F-04)
#   '+' layout: each fin works in its own plane, so pitch is the vertical pair,
#   yaw the horizontal pair, and roll is common to all four in the same sense.
#   Clipping is applied per fin, after mixing.
# ─────────────────────────────────────────────────────────────────────────────
def mix_plus(dp, dy, dr):
    """Cruciform '+' mixing. dp, dy, dr are arrays (or scalars)."""
    return np.stack([dp + dr, dy + dr, -dp + dr, -dy + dr], axis=-1)


def mixing_selftest() -> list[tuple[str, bool, str]]:
    """The three invariants the audit's mixing cases assert."""
    out = []
    d = mix_plus(5.0, 0.0, 0.0)
    out.append(("'+' pure pitch -> fins 2,4 = 0", bool(np.all(d[[1, 3]] == 0.0)), str(d)))
    d = mix_plus(0.0, 0.0, 2.0)
    out.append(("'+' pure roll -> all fins equal", bool(np.all(d == 2.0)), str(d)))
    d = mix_plus(0.0, 0.0, 0.0)
    out.append(("zero command -> zero deflection", bool(np.all(d == 0.0)), str(d)))
    d = mix_plus(np.array([1.0, 2.0]), np.array([3.0, 4.0]), np.array([0.5, 0.5]))
    ok = d.shape == (2, 4) and bool(np.allclose(d.sum(axis=1), 4 * 0.5))
    out.append(("roll sums over the four fins", ok, str(d.tolist())))
    return out


# ─────────────────────────────────────────────────────────────────────────────
# QUATERNION HELPERS (vectorised)
# ─────────────────────────────────────────────────────────────────────────────
def quat_to_dcm(q: np.ndarray) -> np.ndarray:
    w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    n = q.shape[0]
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z)
    R[:, 0, 1] = 2 * (x * y - w * z)
    R[:, 0, 2] = 2 * (x * z + w * y)
    R[:, 1, 0] = 2 * (x * y + w * z)
    R[:, 1, 1] = 1 - 2 * (x * x + z * z)
    R[:, 1, 2] = 2 * (y * z - w * x)
    R[:, 2, 0] = 2 * (x * z - w * y)
    R[:, 2, 1] = 2 * (y * z + w * x)
    R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def quat_deriv(q: np.ndarray, om: np.ndarray) -> np.ndarray:
    w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    wx, wy, wz = om[:, 0], om[:, 1], om[:, 2]
    out = np.empty_like(q)
    out[:, 0] = 0.5 * (-x * wx - y * wy - z * wz)
    out[:, 1] = 0.5 * (w * wx + y * wz - z * wy)
    out[:, 2] = 0.5 * (w * wy + z * wx - x * wz)
    out[:, 3] = 0.5 * (w * wz + x * wy - y * wx)
    return out


def normalize(q: np.ndarray) -> np.ndarray:
    return q / np.linalg.norm(q, axis=1, keepdims=True)


# ─────────────────────────────────────────────────────────────────────────────
# GAINS — exactly the audit's design rules, evaluated at the design point
# ─────────────────────────────────────────────────────────────────────────────
def design_point_gains(cfg: Config, deck: Deck) -> dict:
    rho, a = isa_rho_a(np.array([cfg.h0]))
    qbar = 0.5 * rho[0] * cfg.v0 ** 2
    m = cfg.mass * (1 - 0.5 * cfg.prop_fraction)
    c = deck.at(np.array([cfg.v0 / a[0]]))
    wn = math.sqrt(qbar * cfg.S_ref * cfg.L_ref * abs(c["cma"][0]) / cfg.I_yy)
    bw = 1.5 * wn
    K_q = 2 * cfg.zeta * wn * cfg.I_yy / (qbar * cfg.S_ref * cfg.L_ref * abs(c["cmd"][0]))
    K_a = m / (qbar * cfg.S_ref * c["cn"][0])
    K_acc = 0.30 * bw * K_a          # (kept for reference; cascade used instead)
    k_alpha = 0.30 * bw              # alpha/beta loop bandwidth, rad/s
    k_i = 0.40 * k_alpha             # incidence-loop integral gain
    return {"qbar": qbar, "mach": cfg.v0 / a[0], "omega_n": wn, "BW": bw,
            "K_q": K_q, "K_a": K_a, "K_acc": K_acc, "k_alpha": k_alpha,
            "k_i": k_i, "cn": c["cn"][0], "cma": c["cma"][0], "cmd": c["cmd"][0]}


# ─────────────────────────────────────────────────────────────────────────────
# SIMULATION
# ─────────────────────────────────────────────────────────────────────────────
def simulate(cfg: Config, deck: Deck, n_runs: int, seed: int = 0,
             dispersions: bool = True, probe: list | None = None) -> dict:
    rng = np.random.default_rng(seed)
    g = design_point_gains(cfg, deck)
    kq = g["K_q"] * cfg.bw_scale
    k_a = g["K_a"]
    if cfg.eta_ff:
        _c = deck.at(np.array([g["mach"]]))
        _eta = 1.0 + _c["cnd"][0] * _c["cma"][0] / (_c["cmd"][0] * _c["cn"][0])
        k_a = k_a / max(_eta, 0.1)      # invert the NET lift, not the bare C_N_alpha
    k_alpha = g["k_alpha"] * cfg.bw_scale
    k_i = g["k_i"] * cfg.bw_scale * cfg.ki_mult

    disp = cfg.disp if dispersions else {k: 0.0 for k in cfg.disp}
    n = n_runs

    # per-run parameters
    m_scale = 1 + disp["mass"] * rng.standard_normal(n)
    cn_scale = (1 + disp["cn"] * rng.standard_normal(n)) * cfg.cn_mult
    ca_scale = 1 + disp["ca"] * rng.standard_normal(n)
    th_scale = (1 + disp["thrust"] * rng.standard_normal(n)) * cfg.thrust_mult
    tau = cfg.tau_act * cfg.tau_mult * (1 + disp["tau"] * rng.standard_normal(n))
    gain_scale = 1 + disp["gain"] * rng.standard_normal(n)
    att_err = np.radians(disp["att_deg"]) * rng.standard_normal(n)
    misalign = np.abs(disp["misalign_m"] * rng.standard_normal(n))

    # deterministic inertia corner: the moment of inertia enters the gain set and
    # the pitch equation, so one multiplier covers both
    I_yy_eff = cfg.I_yy * cfg.iyy_mult
    m0 = cfg.mass * m_scale * cfg.mass_mult
    mdot = cfg.thrust * th_scale / (cfg.isp * G0)
    # A kg/s rate may not exceed "all the propellant in MIN_BURN_TIME_S": the old
    # line compared a rate with a mass and leaned on "/ 1.0" to make the units
    # pass. Same number, honest dimensions.
    MIN_BURN_TIME_S = 1.0
    mdot = np.minimum(mdot, m0 * cfg.prop_fraction / MIN_BURN_TIME_S)
    prop = cfg.prop_fraction * m0
    # no motor -> no mass flow; guard the 0/0 that would otherwise poison m_live
    burn_time = np.where(mdot > 0, prop / np.maximum(mdot, 1e-12), np.inf)

    # initial state, body x aligned with velocity, plus attitude dispersion
    fpa = math.radians(cfg.fpa0_deg)
    v_hat = np.array([math.cos(fpa), 0.0, -math.sin(fpa)])
    vel = np.tile(cfg.v0 * v_hat, (n, 1))
    # small heading dispersion: rotate velocity in the y-z sense via attitude
    theta = np.arctan2(-vel[:, 2], vel[:, 0]) + att_err
    pos = np.tile(np.array([0.0, 0.0, -cfg.h0]), (n, 1))
    q = np.stack([np.cos(theta / 2), np.zeros(n),
                  np.sin(theta / 2), np.zeros(n)], axis=1)
    om = np.zeros((n, 3))
    delta = np.zeros((n, 4))
    int_alpha = np.zeros(n)      # integral of incidence error (trim rejection)
    int_beta = np.zeros(n)
    miss = np.full(n, np.inf)
    miss_vec = np.zeros((n, 3))
    t_close = np.zeros(n)
    alive = np.ones(n, dtype=bool)
    sat_frac = np.zeros(n)
    n_ctrl = 0
    a_cmd_hist = []

    tgt_p = np.tile(np.array(cfg.tgt_pos0), (n, 1))
    tgt_v0 = np.array(cfg.tgt_vel0)
    tgt_a = np.array(cfg.tgt_acc)

    dmax = math.radians(cfg.delta_max_deg)
    drate = math.radians(cfg.delta_rate_max_deg)
    # roll moment arm: spanwise station of the fin centre of pressure, taken at
    # mid-span from the body surface (an L0 assumption, from the deck geometry)
    _span = float(deck.geometry.get("fin_exposed_span_m", 0.0))
    r_roll = (0.5 * cfg.L_ref + 0.5 * _span) if _span > 0 else 0.0
    dr_cmd = math.radians(cfg.roll_cmd_deg)
    a_cmd = np.zeros((n, 3))

    n_steps = int(cfg.t_end / cfg.dt)
    for step in range(n_steps):
        t = step * cfg.dt
        R = quat_to_dcm(q)
        RT = np.transpose(R, (0, 2, 1))

        h = -pos[:, 2]
        rho, a_snd = isa_rho_a(h)
        V = np.linalg.norm(vel, axis=1)
        V = np.maximum(V, 1.0)
        mach = V / a_snd
        qbar = 0.5 * rho * V ** 2
        c = deck.at(mach)

        # F-12: the equations of motion, the accelerometer and the scheduled gains
        # must all reference the SAME mass. With mass_dynamics off this is the
        # take-off mass and the old behaviour is reproduced bit for bit.
        if cfg.mass_dynamics:
            burnt = np.minimum(t, burn_time)
            m_live = np.maximum(m0 - mdot * burnt, m0 * (1.0 - cfg.prop_fraction))
        else:
            m_live = m0

        if cfg.gain_schedule:
            # K_a and K_q both scale with 1/qbar and with the live lift slope, so a
            # gain frozen at the design point is only correct at t = 0.
            cn_ = c["cn"]
            # trim factor: deflecting the tail to balance the moment removes part
            # of the lift it would otherwise give, so the alpha that produces a
            # commanded acceleration is larger than the bare C_N_alpha implies
            eta_ = 1.0 + c["cnd"] * c["cma"] / (c["cmd"] * cn_ + 1e-12)
            eta_ = np.maximum(eta_, 0.1) if cfg.eta_ff else 1.0
            k_a_s = m_live / (qbar * cfg.S_ref * cn_ * eta_)
            wn_s = np.sqrt(qbar * cfg.S_ref * cfg.L_ref * np.abs(c["cma"]) / I_yy_eff)
            kq_s = (2 * cfg.zeta * wn_s * I_yy_eff
                    / (qbar * cfg.S_ref * cfg.L_ref * np.abs(c["cmd"]) + 1e-12))
            k_a_s = np.clip(k_a_s, 0.2 * k_a, 5.0 * k_a)
            kq_s = np.clip(kq_s, 0.2 * kq, 5.0 * kq)
        else:
            k_a_s, kq_s = k_a, kq * gain_scale

        cn_a = c["cn"] * cn_scale
        ca = c["ca"] * ca_scale
        cm_a = c["cma"] * cn_scale
        cm_d = c["cmd"]
        cn_d = c["cnd"]

        vb = np.einsum("nij,nj->ni", RT, vel)
        alpha = np.arctan2(vb[:, 2], vb[:, 0])
        beta = np.arcsin(np.clip(vb[:, 1] / V, -0.99, 0.99))

        # control deflection actually achieved, resolved to pitch/yaw
        dp = 0.5 * (delta[:, 0] - delta[:, 2])
        dy = 0.5 * (delta[:, 1] - delta[:, 3])

        # aerodynamic forces, body axes
        # Tail control: a fin deflected to give a nose-up moment pushes the tail
        # DOWN, so Fz_fin = +qbar*S*C_N_delta*dp and My = arm*Fz_fin. Force and
        # moment MUST agree through the arm, or the loop closes on a phantom.
        Fx = -qbar * cfg.S_ref * ca
        Fy = -qbar * cfg.S_ref * cn_a * beta - qbar * cfg.S_ref * cn_d * dy
        Fz = -qbar * cfg.S_ref * cn_a * alpha + qbar * cfg.S_ref * cn_d * dp
        thrust_now = np.where(t < burn_time, cfg.thrust * th_scale, 0.0)
        Fx = Fx + thrust_now

        # moments, body axes.
        # NOTE (sign trap): in the z-down aeroballistic frame the pitch and yaw
        # static moments carry OPPOSITE signs for the same C_m_alpha.
        #   alpha > 0 (velocity below the nose)  -> nose rotates DOWN  -> My < 0
        #   beta  > 0 (velocity right of the nose) -> nose rotates RIGHT -> Mz > 0
        # Getting this symmetric is the classic "missile turns the wrong way" bug.
        damp = qbar * cfg.S_ref * cfg.L_ref ** 2 / (2 * V)
        My = (qbar * cfg.S_ref * cfg.L_ref * cm_a * alpha
              + qbar * cfg.S_ref * cfg.L_ref * cm_d * dp
              + damp * (-12.0) * om[:, 1])
        Mz = (-qbar * cfg.S_ref * cfg.L_ref * cm_a * beta
              + qbar * cfg.S_ref * cfg.L_ref * cm_d * dy
              + damp * (-12.0) * om[:, 2])
        # roll: each fin carries half of the pair force the deck's C_N_delta
        # describes, so all four give 2*qbar*S_ref*C_N_delta*dr, at r_roll
        dr_act = 0.25 * np.sum(delta, axis=1)
        Mx = (damp * (-2.0) * om[:, 0]
              + 2.0 * qbar * cfg.S_ref * cn_d * dr_act * r_roll)

        F = np.stack([Fx, Fy, Fz], axis=1)
        M = np.stack([Mx, My, Mz], axis=1)

        acc = np.einsum("nij,nj->ni", R, F / m_live[:, None])
        acc[:, 2] += G0
        I = np.stack([np.full(n, cfg.I_xx), np.full(n, I_yy_eff),
                      np.full(n, I_yy_eff)], axis=1)
        Iw = I * om
        gyro = np.cross(om, Iw)
        omdot = (M - gyro) / I

        # integrate
        vel = vel + cfg.dt * acc
        pos = pos + cfg.dt * vel
        om = om + cfg.dt * omdot
        q = normalize(q + cfg.dt * quat_deriv(q, om))

        # target motion — position MUST be integrated with the same velocity
        # history the guidance assumes, or every shot carries a phantom bias
        tgt_v = np.tile(tgt_v0, (n, 1)) + tgt_a * t
        tgt_p = tgt_p + cfg.dt * tgt_v

        # ── guidance, 100 Hz ──
        if step % cfg.guid_div == 0:
            r = tgt_p - pos
            Rn = np.linalg.norm(r, axis=1)
            Vc = -np.sum(r * (tgt_v - vel), axis=1) / np.maximum(Rn, 1e-6)
            vrel = tgt_v - vel
            rhat = r / np.maximum(Rn, 1e-6)[:, None]
            vperp = vrel - np.sum(vrel * rhat, axis=1)[:, None] * rhat
            lam_dot = vperp / np.maximum(Rn, 1e-6)[:, None]
            noise = rng.standard_normal((n, 3)) * math.radians(cfg.sigma_los_deg_s)
            lam_meas = lam_dot + noise * np.array([0.0, 1.0, 1.0])
            a_cmd = cfg.nav_ratio * np.maximum(Vc, 0.0)[:, None] * lam_meas
            if cfg.law == "APN":
                # target accel perpendicular to LOS
                aT_perp = tgt_a - np.sum(tgt_a * rhat, axis=1)[:, None] * rhat
                a_cmd = a_cmd + 0.5 * cfg.nav_ratio * aT_perp
            mag = np.linalg.norm(a_cmd, axis=1)
            over = mag > cfg.a_max
            if np.any(over):
                a_cmd[over] *= (cfg.a_max / mag[over])[:, None]
            a_cmd_hist.append(float(np.mean(mag)))
            guide_tgo = Rn / np.maximum(Vc, 1e-6)
            guide_Vc = Vc
            if cfg.step_accel is not None:
                a_cmd = np.tile(np.array(cfg.step_accel, dtype=float), (n, 1))

        # ── autopilot, 500 Hz ──
        n_ctrl += 1
        Rc = quat_to_dcm(q)
        RTc = np.transpose(Rc, (0, 2, 1))
        # desired TOTAL acceleration -> body frame, minus gravity = aero demand
        a_des = np.einsum("nij,nj->ni", RTc, a_cmd)
        g_body = np.einsum("nij,j->ni", RTc, np.array([0.0, 0.0, G0]))
        a_req = a_des - g_body
        a_meas = np.stack([np.zeros(n), Fy / m_live, Fz / m_live], axis=1)

        # Cascade: accel -> alpha/beta -> rate -> fin.
        # Direct accel->rate closure fights the tail-control non-minimum-phase
        # zero (fin force opposes the steady-state force), so the accel demand is
        # inverted to an incidence demand and the inner loops track that.
        corr = 0.30 * (a_req - a_meas)          # mild accelerometer loop
        alpha_cmd = -k_a_s * (a_req[:, 2] + corr[:, 2])
        beta_cmd = -k_a_s * (a_req[:, 1] + corr[:, 1])
        err_a = alpha_cmd - alpha
        err_b = beta_cmd - beta
        int_alpha = np.clip(int_alpha + cfg.dt * err_a, -0.6, 0.6)
        int_beta = np.clip(int_beta + cfg.dt * err_b, -0.6, 0.6)
        # PI on incidence: proportional alone leaves a steady-state incidence
        # error in any sustained turn, which the accel loop then reads as a
        # permanent under-command. The integrator supplies the trim moment.
        q_cmd = +k_alpha * err_a + k_i * int_alpha
        r_cmd = -k_alpha * err_b - k_i * int_beta
        dp_cmd = kq_s * (q_cmd - om[:, 1])
        dy_cmd = kq_s * (r_cmd - om[:, 2])

        delta_cmd = mix_plus(dp_cmd, dy_cmd, dr_cmd)
        sat = np.any(np.abs(delta_cmd) > dmax, axis=1)
        sat_frac += sat
        delta_cmd = np.clip(delta_cmd, -dmax, dmax)
        ddelta = (delta_cmd - delta) / tau[:, None]
        ddelta = np.clip(ddelta, -drate, drate)
        delta = np.clip(delta + cfg.dt * ddelta, -dmax, dmax)

        # ── miss tracking ──
        rn = np.linalg.norm(tgt_p - pos, axis=1)
        closer = rn < miss
        miss = np.where(closer, rn, miss)
        miss_vec[closer] = (tgt_p - pos)[closer]
        t_close = np.where(closer, t, t_close)

        if step % 50 == 0:
            alive &= rn > 0.3
            if probe is not None:
                probe.append({
                    "t": t, "range": float(np.mean(rn)),
                    "a_y_meas": float(np.mean(a_meas[:, 1])),
                    "a_z_meas": float(np.mean(a_meas[:, 2])),
                    "a_y_req": float(np.mean(a_req[:, 1])),
                    "a_z_req": float(np.mean(a_req[:, 2])),
                    "alpha_deg": float(np.degrees(np.mean(alpha))),
                    "beta_deg": float(np.degrees(np.mean(beta))),
                    "q": float(np.mean(om[:, 1])), "r": float(np.mean(om[:, 2])),
                    "p": float(np.mean(om[:, 0])), "dr_deg": float(np.degrees(np.mean(dr_act))),
                    "delta_pitch_deg": float(np.degrees(np.mean(dp))),
                    "delta_y_deg": float(np.degrees(np.mean(dy))),
                    "mach": float(np.mean(mach)),
                    "mass_live": float(np.mean(m_live)),
                    "beta_cmd_deg": float(np.degrees(np.mean(beta_cmd))),
                    "int_beta": float(np.mean(int_beta)),
                    "q_cmd": float(np.mean(q_cmd)),
                    "qbar": float(np.mean(qbar)),
                    "mass": float(np.mean(m0)),
                    "sat_now": float(np.mean(sat)),
                    "r_cmd": float(np.mean(r_cmd)),
                    "p_term": float(np.mean(-k_alpha * err_b)),
                    "i_term": float(np.mean(-k_i * int_beta)),
                    "dy_cmd": float(np.mean(dy_cmd)),
                    "int_beta_raw": float(np.mean(np.abs(int_beta) >= 0.599)),
                })

    return {"miss": miss, "miss_vec": miss_vec, "t_close": t_close,
            "sat_frac": sat_frac / max(n_ctrl, 1), "gains": g,
            "probe": probe}


# ─────────────────────────────────────────────────────────────────────────────
# ANALYSIS
# ─────────────────────────────────────────────────────────────────────────────
def cep_stats(miss: np.ndarray) -> dict:
    """Miss statistics.

    CEP is *defined* as the 50 % radius, so the sample median is the estimator,
    not 1.1774*sigma. That identity holds only for a circular Gaussian; when the
    two disagree the distribution is heavy-tailed and the Gaussian form is
    optimistic. Reporting both is how the discrepancy gets detected.
    """
    m = miss[np.isfinite(miss)]
    med = float(np.median(m))
    sigma = math.sqrt(float(np.mean(m ** 2)) / 2.0)
    gauss = 1.1774 * sigma
    return {"n": len(m), "cep_m": med, "median_m": med,
            "mean_m": float(np.mean(m)), "sigma_2d_m": sigma,
            "gauss_cep_m": gauss,
            "tail_ratio": (gauss / med) if med > 1e-9 else float("nan"),
            "p95_m": float(np.percentile(m, 95)), "max_m": float(np.max(m))}


# One closing velocity for the whole package. kappa is normalised by the INITIAL
# closing speed of the engagement (500 + 180 = 680 m/s). The vehicle accelerates
# to ~1 km/s by intercept, so a mean-closing-speed normalisation would put every
# kappa ~25 % lower; that sensitivity is stated in the paper rather than carried
# as a second constant. (Before 3.3 this file used 600.0 and calib.py 680.0 - the
# same quantity, two numbers, a 13 % disagreement no reader could see.)
VC_REF_M_S = 680.0


def kappa_of(cep_m: float, cfg: Config, t_go: float, vc: float = VC_REF_M_S) -> float:
    """kappa such that miss = kappa*N*Vc*sigma_lam*t_go^2 (sigma in rad/s)."""
    denom = cfg.nav_ratio * vc * math.radians(cfg.sigma_los_deg_s) * t_go ** 2
    return cep_m / denom if denom > 1e-12 else float("nan")


def _one(cfg: Config, deck: Deck, n_runs: int, seed: int, **over) -> dict:
    c = Config(**{**asdict(cfg), **over})
    c.disp = cfg.disp
    res = simulate(c, deck, n_runs, seed=seed)
    st = cep_stats(res["miss"])
    return {**st, "sat_frac": float(np.mean(res["sat_frac"])),
            "t_close_s": float(np.mean(res["t_close"])),
            "kappa": kappa_of(st["cep_m"], c, float(np.mean(res["t_close"])))}


def run_bw_sweep(cfg: Config, deck: Deck, n_runs: int, seed: int = 1) -> list:
    """O-2: how miss depends on autopilot bandwidth, at fixed seeker noise."""
    bw0 = design_point_gains(cfg, deck)["BW"]
    rows = []
    for scale in (0.4, 0.7, 1.0, 1.3, 1.6, 2.5):
        r = _one(cfg, deck, n_runs, seed + int(scale * 100), bw_scale=scale)
        r.update(bw_scale=scale, bw_rad_s=bw0 * scale,
                 actuator_phase_lag_deg=math.degrees(math.atan(bw0 * scale * cfg.tau_act)))
        rows.append(r)
    return rows


def run_noise_scaling(cfg: Config, deck: Deck, n_runs: int, seed: int = 5) -> dict:
    """O-1: determine how miss scales with per-sample noise and update rate.

    The classical formula miss = kappa*N*Vc*sigma*t_go^2 assumes sigma is a
    continuous rate noise. Our seeker injects an INDEPENDENT sample every
    guidance update, which is a noise DENSITY, so the miss must fall as the
    update rate rises. Measuring the exponent is the point.
    """
    grid = []
    for f in (50, 100, 200):
        for s in (0.05, 0.2, 0.5, 1.0):
            r = _one(cfg, deck, n_runs, seed + f * 7 + int(s * 1000),
                     guid_div=max(1, int(round(500 / f))), sigma_los_deg_s=s)
            grid.append({**r, "f_guid_hz": f, "sigma_deg_s": s})
    # per-frequency log-log slope in sigma, and the slope in f at fixed sigma
    import numpy as _np
    slopes = {}
    for f in (50, 100, 200):
        b_ = [g for g in grid if g["f_guid_hz"] == f]
        slopes[f] = float(_np.polyfit(
            _np.log([g["sigma_deg_s"] for g in b_]),
            _np.log([max(g["cep_m"], 1e-3) for g in b_]), 1)[0])
    fs = []
    for s in (0.2, 1.0):
        a_ = [g for g in grid if abs(g["sigma_deg_s"] - s) < 1e-9]
        fs.append(float(_np.polyfit(
            _np.log([g["f_guid_hz"] for g in a_]),
            _np.log([max(g["cep_m"], 1e-3) for g in a_]), 1)[0]))
    a = slopes[100]
    b = float(_np.mean(fs))
    return {"grid": grid, "exponent_sigma": float(a), "exponent_freq": float(b),
            "exponent_sigma_by_freq": {str(k): v for k, v in slopes.items()},
            "exponent_freq_by_sigma": dict(zip(["0.2", "1.0"], fs)),
            "note": ("continuous-noise model implies exponent_sigma=1, "
                     "exponent_freq=0. Independent per-sample noise implies "
                     "exponent_freq=-0.5 (noise density). Measured values show "
                     "which regime the loop is actually in.")}


def ideal_run(cfg: Config, deck: Deck) -> dict:
    """Zero dispersion, zero seeker noise: the guidance should null the miss."""
    c = Config(**{**asdict(cfg), "sigma_los_deg_s": 0.0})
    c.disp = {k: 0.0 for k in cfg.disp}
    r = simulate(c, deck, 3, seed=7, dispersions=False)
    return {"miss_m": [float(x) for x in r["miss"]],
            "t_close_s": float(np.mean(r["t_close"])),
            "gains": {k: float(v) for k, v in r["gains"].items()}}


def step_test(cfg: Config, deck: Deck, accel=(0.0, 50.0, 0.0), t_end: float = 4.0):
    """Open-loop autopilot check: constant lateral command, watch it track.

    This is the cheapest possible test that catches a sign error in the control
    path — and the reason a 5-minute linear check belongs before any Monte Carlo.
    """
    c = Config(**{**asdict(cfg), "step_accel": accel,
                  "sigma_los_deg_s": 0.0, "t_end": t_end})
    c.disp = {k: 0.0 for k in cfg.disp}
    probe: list = []
    simulate(c, deck, 2, seed=3, dispersions=False, probe=probe)
    return probe


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n = 60 if args.quick else 400

    deck = Deck()
    cfg = Config()
    g = design_point_gains(cfg, deck)

    checks = mixing_selftest()
    bad = 0
    for name, ok, detail in checks:
        print(f"  {'PASS' if ok else 'FAIL'}  mixing: {name}")
        bad += 0 if ok else 1
    if bad:
        raise SystemExit(f"{bad} mixing check(s) failed")

    print("  reference gains at design point")
    for k, v in g.items():
        print(f"    {k:<10} {v:.5g}")

    print("\n  autopilot step test: a_y command +50 m/s^2")
    print(f"    {'t s':>5} {'a_y req':>8} {'a_y ach':>8} {'beta deg':>9} {'dY deg':>7}")
    for p in step_test(cfg, deck):
        if p["t"] in (0.0, 0.2, 0.5, 1.0, 2.0, 3.0):
            print(f"    {p['t']:>5.1f} {p['a_y_req']:>8.1f} {p['a_y_meas']:>8.1f} "
                  f"{p['beta_deg']:>9.2f} {p['delta_y_deg']:>7.2f}")

    idl = ideal_run(cfg, deck)
    print(f"\n  ideal engagement (no dispersion, no seeker noise)")
    print(f"    miss = {idl['miss_m'][0]:.2f} m   t_close = {idl['t_close_s']:.2f} s")

    print(f"\n  O-2  bandwidth sweep, {n} runs/cell, sigma_los = {cfg.sigma_los_deg_s} deg/s")
    print(f"    {'BW/BW0':>6} {'BW':>7} {'lag':>5} {'CEP':>7} {'gauss':>7} {'p95':>7} "
          f"{'sat':>5} {'kappa':>7} {'ratio':>6}")
    rows = run_bw_sweep(cfg, deck, n)
    for r in rows:
        print(f"    {r['bw_scale']:>6.1f} {r['bw_rad_s']:>7.1f} "
              f"{r['actuator_phase_lag_deg']:>5.1f} {r['cep_m']:>7.2f} "
              f"{r['gauss_cep_m']:>7.2f} {r['p95_m']:>7.1f} {r['sat_frac']:>5.2f} "
              f"{r['kappa']:>7.3f} {r['tail_ratio']:>6.2f}")

    print(f"\n  O-1  noise scaling, {n} runs/cell")
    ns = run_noise_scaling(cfg, deck, n)
    print(f"    {'f Hz':>6} {'sigma d/s':>10} {'CEP m':>8} {'kappa':>7} {'sat':>5}")
    for r in ns["grid"]:
        print(f"    {r['f_guid_hz']:>6.0f} {r['sigma_deg_s']:>10.2f} "
              f"{r['cep_m']:>8.2f} {r['kappa']:>7.3f} {r['sat_frac']:>5.2f}")
    print(f"    exponent on sigma = {ns['exponent_sigma']:.2f}  (classical model: 1.0)")
    print(f"    exponent on f     = {ns['exponent_freq']:.2f}  (classical model: 0.0)")

    if not args.quick:
        with open("mc-results.json", "w") as fh:
            json.dump({"gains": g, "ideal": idl, "bw_sweep": rows,
                       "noise_scaling": ns, "n_runs": n,
                       "config": {k: v for k, v in asdict(cfg).items() if k != "disp"},
                       "dispersions": cfg.disp,
                       "aero_deck_provenance": deck.meta}, fh, indent=2)
        print("\n  wrote mc-results.json")
