"""Figures for Phase 1: the kappa decomposition and the bandwidth bathtub."""
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("mc-results.json") as f:
    res = json.load(f)

# ─────────────────────────────────────────────────────────────
# fig 1: miss vs seeker noise, measured against the kappa formula
# ─────────────────────────────────────────────────────────────
ns = res["noise_scaling"]
grid = ns["grid"]
fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=200)

for f_hz, marker, colr in ((50, "o", "#1f77b4"), (100, "s", "#ff7f0e"),
                           (200, "^", "#2ca02c")):
    rows = sorted([g for g in grid if g["f_guid_hz"] == f_hz],
                  key=lambda g: g["sigma_deg_s"])
    x = [r["sigma_deg_s"] for r in rows]
    y = [r["cep_m"] for r in rows]
    ax.loglog(x, y, marker=marker, ls="-", color=colr, ms=6,
              label=f"measured, {f_hz} Hz guidance")

# reference curve: miss = kappa * N * Vc * sigma_los * t_go^2 with kappa = 1/3.
# 1/3 is a PLACEHOLDER, not the classical coefficient (that is K_FN ~ 0.56 in the
# sqrt(T*Phi) normalisation); the attribution was withdrawn in the paper, §6.1.
r0 = float(np.linalg.norm(np.array(res["config"]["tgt_pos0"])))
tgo = float(res["ideal"]["t_close_s"])
Vc = r0 / tgo          # mean closing speed over the engagement
N = float(res["config"]["nav_ratio"])
sig = np.logspace(-2, 0.1, 60)
classical = (1.0 / 3.0) * N * Vc * np.radians(sig) * tgo ** 2
ax.loglog(sig, classical, "k--", lw=1.4,
          label=r"$\kappa N V_c \sigma\ t_{go}^2$, placeholder $\kappa=1/3$")

floor = float(np.mean(res["ideal"]["miss_m"]))
ax.axhline(floor, color="#555", ls=":", lw=1,
           label=f"quadrature floor {floor:.2f} m (dispersion)")
# fitted law: miss = c * sigma * Vc * tgo^2 / sqrt(f)
C_FIT = float(ns.get("c_fit", 0.0255))
for f_hz, colr in ((50, "#1f77b4"), (100, "#ff7f0e"), (200, "#2ca02c")):
    m_ = C_FIT * np.radians(sig) * Vc * tgo ** 2 / np.sqrt(f_hz)
    ax.loglog(sig, m_, ":", color=colr, lw=1.2, alpha=0.9)
ax.set_xlabel(r"seeker LOS-rate noise $\sigma_\lambda$  (deg/s)")
ax.set_ylabel("CEP (m)")
ax.set_title("Miss $\\propto \\sigma^{1.0}\\,f^{-0.5}$: the guidance-rate term is "
             "missing from the classical formula\n"
             "dotted = fitted $c\\,\\sigma V_c t_{go}^2/\\sqrt{f}$,  $c$ = "
             f"{C_FIT:.3f}", fontsize=8.5)
ax.grid(which="both", alpha=0.22)
ax.legend(fontsize=7.5, loc="lower right")
fig.tight_layout()
fig.savefig("fig-kappa-noise.png")
print("wrote fig-kappa-noise.png")

# ─────────────────────────────────────────────────────────────
# fig 2: bandwidth bathtub
# ─────────────────────────────────────────────────────────────
bw = res["bw_sweep"]
fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=200)
x = [r["bw_scale"] for r in bw]
cep = np.array([r["cep_m"] for r in bw])
p95 = np.array([r["p95_m"] for r in bw])
sat = np.array([r["sat_frac"] for r in bw])

ax.fill_between(x, cep, p95, color="#1f77b4", alpha=0.18, label="p95 envelope")
ax.loglog(x, cep, "o-", color="#1f77b4", ms=6, label="CEP (median miss)")
floor = float(np.mean(res["ideal"]["miss_m"]))
ax.axhline(floor, color="k", ls=":", lw=1,
           label=f"deterministic floor {floor:.2f} m")

i = int(np.argmin(cep))
ax.annotate(f"plateau {x[2]:.1f}-{x[4]:.1f}x design BW\nCEP ~ {cep[i]:.2f} m",
            xy=(x[i], cep[i]), xytext=(x[i] * 1.45, cep[i] * 6),
            fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.9))

ax2 = ax.twinx()
ax2.plot(x, sat * 100, "s--", color="#d62728", ms=5, alpha=0.8)
ax2.set_ylabel("actuator rate-limit saturation (%)", color="#d62728")
ax2.tick_params(axis="y", colors="#d62728")
ax2.set_ylim(-5, 105)

ax2.annotate("rate-limited:\n95 % saturated", xy=(x[-1], sat[-1] * 100),
             xytext=(x[-1] * 0.72, 55), fontsize=7.5, color="#d62728",
             arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.8))
ax.annotate("loop too slow:\ncannot hold trim", xy=(x[0], cep[0]),
            xytext=(x[0] * 1.05, cep[0] * 0.45), fontsize=7.5, color="#1f77b4",
            arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.8))
ax.set_xlim(x[0] * 0.86, x[-1] * 1.16)

ax.set_xlabel(r"autopilot bandwidth / design bandwidth  ($\omega_n$ scaled)")
ax.set_ylabel("miss distance (m)")
ax.set_title("There is an optimum autopilot bandwidth, and both sides fail\n"
             "for different reasons: too slow to track vs. rate-limited actuator",
             fontsize=9)
ax.grid(which="both", alpha=0.22)
ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig("fig-bw-bathtub.png")
print("wrote fig-bw-bathtub.png")
