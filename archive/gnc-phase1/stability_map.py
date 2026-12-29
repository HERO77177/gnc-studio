#!/usr/bin/env python3
"""
stability_map.py — O-3: closed-loop stability of FIXED gains across the flight
envelope, by eigenvalue analysis of the linearised pitch loop.

Why this matters
  `gnc_ref.py` and the audit both emit a single (K_q, K_a) evaluated at one
  design point. Every real flight crosses a range of q and Mach. This script
  answers the question the tool silently skips: over what envelope do those
  fixed gains remain stable, and how much gain error do they tolerate?

Plant (body z-down, positive alpha nose-up):
    alpha_dot = q + Z_a*alpha + Z_d*delta
    q_dot     = M_a*alpha + M_q*q + M_d*delta
    delta_dot = (delta_cmd - delta)/tau
  with
    Z_a = -qbar*S*C_Na/(m*V)      Z_d = +qbar*S*C_Nd/(m*V)   (tail force sign)
    M_a =  qbar*S*L*C_ma/Iyy      M_d =  qbar*S*L*|C_md|/Iyy
    M_q =  qbar*S*L^2*C_mq/(2*V*Iyy)

Flight controller (as implemented in sixdof.py):
    q_cmd = k_a_loop*(0 - alpha) + k_i*i_a       (alpha_cmd = 0 at trim)
    delta_cmd = K_q*(q_cmd - q)                  i_a_dot = -alpha

Outputs
  stability-map.json, fig-stability-map.png, fig-damping-cut.png

Run: python3 stability_map.py
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from sixdof import Config, Deck, design_point_gains, G0

MASS_EVAL = 160.0        # mid-burn mass, matching K_a's design basis


def plant_matrices(mach: float, h: float, deck: Deck, cfg: Config) -> dict:
    """Linear pitch-loop matrices at one (M, h)."""
    from sixdof import isa_rho_a
    rho, a = isa_rho_a(np.array([h]))
    V = mach * a[0]
    qbar = 0.5 * rho[0] * V ** 2
    c = deck.at(np.array([mach]))
    S, L, Iyy = cfg.S_ref, cfg.L_ref, cfg.I_yy
    Z_a = -qbar * S * c["cn"][0] / (MASS_EVAL * V)
    Z_d = qbar * S * c["cnd"][0] / (MASS_EVAL * V)
    M_a = qbar * S * L * c["cma"][0] / Iyy
    M_d = qbar * S * L * abs(c["cmd"][0]) / Iyy
    M_q = qbar * S * L ** 2 * (-12.0) / (2 * V * Iyy)
    return {"Z_a": Z_a, "Z_d": Z_d, "M_a": M_a, "M_d": M_d, "M_q": M_q,
            "qbar": qbar, "V": V, "cn": c["cn"][0], "cma": c["cma"][0],
            "cmd": abs(c["cmd"][0])}


def bandwidth_of(A: np.ndarray, B: np.ndarray, C: np.ndarray) -> float:
    """-3 dB bandwidth of the accel-command -> accel-response transfer function."""
    ws = np.logspace(-2, 3, 400)
    H = []
    for w in ws:
        M = 1j * w * np.eye(A.shape[0]) - A
        try:
            H.append(abs(C @ np.linalg.solve(M, B)))
        except np.linalg.LinAlgError:
            H.append(np.nan)
    H = np.array(H)
    if not np.isfinite(H[0]) or H[0] <= 0:
        return float("nan")
    ref = H[0] / math.sqrt(2.0)
    below = np.where(H < ref)[0]
    return float(ws[below[0]]) if len(below) else float("nan")


def closed_loop(mach: float, h: float, deck: Deck, cfg: Config,
                g: dict, gain_scale: float = 1.0, tau_scale: float = 1.0) -> dict:
    p = plant_matrices(mach, h, deck, cfg)
    kq = g["K_q"] * gain_scale
    ka = g["k_alpha"] * gain_scale
    ki = g["k_i"] * gain_scale
    tau = cfg.tau_act * tau_scale
    A = np.array([
        [p["Z_a"], 1.0, p["Z_d"], 0.0],
        [p["M_a"], p["M_q"], p["M_d"], 0.0],
        [-kq * ka / tau, -kq / tau, -1.0 / tau, kq * ki / tau],
        [-1.0, 0.0, 0.0, 0.0],
    ])
    B = np.array([0.0, 0.0, kq * (-ka * g["K_a"]) / tau, 0.0])
    C = np.array([p["V"] * p["Z_a"], 0.0, 0.0, 0.0])
    bw_cl = bandwidth_of(A, B, C)
    eig = np.linalg.eigvals(A)
    re, im = eig.real, eig.imag
    stable = bool(np.all(re < 0))
    # dominant (slowest) oscillatory or real mode
    idx = np.argmax(re)
    wn = float(abs(eig[idx]))
    # zeta is only meaningful for a complex pair; for a dominant real pole
    # report the time constant instead of pretending zeta == 1
    oscillatory = abs(im[idx]) > 1e-9
    zeta = float(-re[idx] / wn) if (oscillatory and wn > 1e-12) else float("nan")
    tau_dom = float(-1.0 / re[idx]) if re[idx] < -1e-12 else float("inf")
    # margin: smallest gain multiplier >1 that destabilises
    gm = None
    for k in np.arange(1.0, 8.01, 0.05):
        Ak = A.copy()
        Ak[2, 0] = -kq * k * ka / tau
        Ak[2, 1] = -kq * k / tau
        Ak[2, 3] = kq * k * ki / tau
        if np.any(np.linalg.eigvals(Ak).real >= 0):
            gm = 20 * math.log10(k)
            break
    sigma = float(-re[idx])          # dominant-pole decay rate, 1/s (>0 stable)
    return {"stable": stable, "zeta": zeta, "wn": wn, "tau_dom": tau_dom,
            "sigma": sigma, "bw_closed_loop": bw_cl,
            "oscillatory": bool(oscillatory), "gain_margin_db": gm,
            "omega_n_airframe": math.sqrt(abs(p["M_a"])) if p["M_a"] < 0 else float("nan"),
            "actuator_ratio": g["BW"] * tau, **{k: float(v) for k, v in p.items()}}


def sweep(deck: Deck, cfg: Config, g: dict) -> dict:
    hs = np.arange(0.0, 15001.0, 1000.0)
    ms = np.arange(0.5, 3.01, 0.1)
    zeta = np.full((len(hs), len(ms)), np.nan)
    gm = np.full((len(hs), len(ms)), np.nan)
    sigma = np.full((len(hs), len(ms)), np.nan)
    bwm = np.full((len(hs), len(ms)), np.nan)
    unstable = np.zeros_like(zeta, dtype=bool)
    for i, h in enumerate(hs):
        for j, m in enumerate(ms):
            r = closed_loop(float(m), float(h), deck, cfg, g)
            zeta[i, j] = r["zeta"]
            sigma[i, j] = r["sigma"]
            bwm[i, j] = r["bw_closed_loop"]
            unstable[i, j] = not r["stable"]
            if r["gain_margin_db"] is not None:
                gm[i, j] = r["gain_margin_db"]
    return {"hs": hs, "ms": ms, "zeta": zeta, "gm": gm, "sigma": sigma, "bwm": bwm,
            "unstable": unstable}


def main() -> None:
    deck = Deck()
    cfg = Config()
    g = design_point_gains(cfg, deck)

    print("  design point check")
    d = closed_loop(cfg.v0 / 340.0 * (340.0 / 340.0), cfg.h0, deck, cfg, g)
    dp = closed_loop(g["mach"], cfg.h0, deck, cfg, g)
    print(f"    zeta_cl = {dp['zeta']:.3f}   gain margin = "
          f"{dp['gain_margin_db'] if dp['gain_margin_db'] is not None else float('inf'):.2f} dB")
    print(f"    actuator lag at design BW: {dp['actuator_ratio']:.3f} rad "
          f"({math.degrees(math.atan(dp['actuator_ratio'])):.1f} deg)")

    print("\n  gain tolerance at the design point")
    for k in (0.9, 1.0, 1.1, 1.2, 1.3):
        r = closed_loop(g["mach"], cfg.h0, deck, cfg, g, gain_scale=k)
        print(f"    gain x{k:.1f}: {'STABLE' if r['stable'] else 'UNSTABLE':<8} "
              f"zeta {r['zeta']:+.3f}")

    print("\n  envelope sweep (16 altitudes x 26 Mach)")
    sw = sweep(deck, cfg, g)
    frac = float(sw["unstable"].mean())
    print(f"    unstable cells: {frac*100:.1f} %")
    ss = np.where(sw["unstable"], np.nan, sw["bwm"])
    print(f"    achieved BW: min {np.nanmin(ss):.1f}  median {np.nanmedian(ss):.1f} "
          f" max {np.nanmax(ss):.1f} 1/s")
    print(f"    spread max/min = {np.nanmax(ss)/np.nanmin(ss):.1f}x with FIXED gains")

    # ── figure 1: dominant-pole decay rate across the envelope ──
    sig = np.where(sw["unstable"], np.nan, sw["bwm"])
    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=200)
    im = ax.pcolormesh(sw["ms"], sw["hs"] / 1000.0, sig, cmap="viridis",
                       shading="auto")
    ax.contourf(sw["ms"], sw["hs"] / 1000.0, sw["unstable"].astype(float),
                levels=[0.5, 1.5], colors="none", hatches=["////"], alpha=0)
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("achieved closed-loop bandwidth (1/s)")
    ax.plot([g["mach"]], [cfg.h0 / 1000.0], "w*", ms=13,
            markeredgecolor="k", label="design point")
    ax.set_xlabel("Mach")
    ax.set_ylabel("altitude (km)")
    ax.set_title("Fixed design-point gains across the envelope\n"
                 "colour = achieved accel-loop bandwidth; hatched = unstable",
                 fontsize=9)
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig("fig-stability-map.png")
    print("    wrote fig-stability-map.png")

    # ── figure 2: Mach cut ──
    fig2, ax2 = plt.subplots(figsize=(7.2, 3.4), dpi=200)
    for h in (0.0, 5000.0, 10000.0):
        s_ = []
        for m in sw["ms"]:
            r = closed_loop(float(m), h, deck, cfg, g)
            s_.append(r["bw_closed_loop"] if r["stable"] else np.nan)
        ax2.semilogy(sw["ms"], s_, label=f"{h/1000:.0f} km")
    ax2.axvline(g["mach"], color="k", ls="--", lw=0.8, label="design Mach")
    ax2.set_xlabel("Mach")
    ax2.set_ylabel("achieved BW (1/s)")
    ax2.set_title("Achieved closed-loop bandwidth with fixed gains", fontsize=9)
    ax2.grid(alpha=0.25, which="both")
    ax2.legend(fontsize=8)
    fig2.tight_layout()
    fig2.savefig("fig-damping-cut.png")
    print("    wrote fig-damping-cut.png")

    # ── export ──
    out = {
        "schema": "stability-map/1.0",
        "gains": {k: float(v) for k, v in g.items()},
        "design_point": {"mach": g["mach"], "alt_m": cfg.h0,
                         "bw_closed_loop": dp["bw_closed_loop"],
                         "sigma_cl": dp["sigma"],
                         "zeta_cl_oscillatory_only": dp["zeta"],
                         "gain_margin_db": dp["gain_margin_db"],
                         "actuator_lag_rad": dp["actuator_ratio"]},
        "envelope": {"n_alt": len(sw["hs"]), "n_mach": len(sw["ms"]),
                     "unstable_fraction": frac,
                     "bw_min": float(np.nanmin(ss)),
                     "bw_max": float(np.nanmax(ss)),
                     "bw_median": float(np.nanmedian(ss)),
                     "bw_spread_ratio": float(np.nanmax(ss) / np.nanmin(ss))},
        "gain_tolerance": {f"{k:.1f}": closed_loop(g["mach"], cfg.h0, deck, cfg,
                                                   g, gain_scale=k)["stable"]
                           for k in (0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0)},
        "notes": [
            "Linearised pitch loop only; no saturation, no nonlinear aero.",
            "Fixed gains from design_point_gains(); plant varies with (M, h).",
            "Unstable cells are plotted as NaN so they do not contaminate "
            "the colour scale; the hatch marks them.",
        ],
    }
    with open("stability-map.json", "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print("    wrote stability-map.json")


if __name__ == "__main__":
    main()
