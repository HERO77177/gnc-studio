"""Phase 3 figure set. Style spec: Paper-Architecture.md §6.

Palette luminance: rust and teal differ by 16/255, so no panel distinguishes
series by colour alone — every series carries a distinct marker AND dash.
"""
import json, math, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

sys.path.insert(0, "../gnc-phase1")

INK, RULE = "#1b1a17", "#ddd7cb"
RUST, TEAL, AMBER, GREEN = "#a8412a", "#2c5a5e", "#a8730f", "#3f6b3a"
MM = 1 / 25.4
W1, W2 = 88 * MM, 180 * MM

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["DejaVu Serif"],
    "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "axes.linewidth": 0.5, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "hatch.linewidth": 0.4, "legend.frameon": False, "legend.fontsize": 6.8, "legend.handlelength": 2.2,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "figure.facecolor": "white",
})
L1, L15, L2 = dict(lw=1.0), dict(lw=1.5), dict(lw=2.0)


def clean(ax, grid=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid:
        ax.grid(True, color=RULE, lw=0.4, zorder=0)
        ax.set_axisbelow(True)


# ─────────────────────────────────────────────────────────── F1
def f1():
    fig, ax = plt.subplots(figsize=(W1, 44 * MM))
    stages = ["v1\nbaseline", "after F-01\n(ISA density)", "after F-05\n(C_N semantics)"]
    vals = [1.0, 1.84, 21.1]
    bars = ax.bar(range(3), vals, width=0.55, color="white", edgecolor=INK, lw=0.6)
    bars[1].set_facecolor(RULE)
    bars[2].set_facecolor(RUST)
    bars[2].set_hatch("///")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 40)
    ax.set_ylabel("normal force, relative")
    ax.set_xticks(range(3))
    ax.set_xticklabels(stages, fontsize=6.6)
    for i, v in enumerate(vals):
        ax.annotate(f"{v:.2f}×" if i else "1.00×", (i, v), textcoords="offset points",
                    xytext=(0, 3), ha="center", fontsize=7)
    ax.annotate("×1.84", xy=(0.5, 1.4), ha="center", fontsize=6.6, color=TEAL)
    ax.annotate("×11.5", xy=(1.5, 7.2), ha="center", fontsize=6.6, color=TEAL)
    ax.axhline(1.0, color=INK, lw=0.5, ls=(0, (4, 2)))
    clean(ax, grid=True)
    fig.savefig("fig/F1-cascade.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F2
def f2():
    decks = [("REF-BF-201 (scheme D)", "../gnc-phase1/aero-deck-REF-BF-201.json", TEAL, "s", (0, (5, 2))),
             ("REF-BF-202 (L0)", "aero-deck-REF-BF-202.json", RUST, "o", "solid"),
             ("REF-BF-202 (ALT)", "aero-deck-REF-BF-202-ALT.json", AMBER, "^", (0, (1, 1.5)))]
    fig, ax = plt.subplots(figsize=(W1, 46 * MM))
    ax.axvspan(0.85, 4.0, color=RULE, alpha=0.45, lw=0, zorder=0)
    for name, path, col, mk, ls in decks:
        d = json.load(open(path))["deck"]
        M = np.array([r["M"] for r in d])
        sm = np.array([r.get("static_margin_cal", -r["C_m_alpha"] / r["C_N_alpha"]) for r in d])
        ax.plot(M, sm, color=col, ls=ls, lw=1.2, zorder=3,
                marker=mk, markevery=8, ms=3.2, mfc="white", mew=0.7)
    ax.axhline(0, color=INK, lw=0.5, ls=(0, (4, 2)))
    ax.set_xlabel("Mach")
    ax.set_ylabel("static margin, cal")
    ax.set_xlim(0.3, 4.0)
    ax.set_ylim(-0.3, 2.2)
    ax.annotate("declared invalid above M 0.85", xy=(0.88, 2.02), fontsize=6.2, color="#5a564d", ha="left")
    ax.annotate("1.04", xy=(1.56, 1.04), xytext=(1.78, 0.66), fontsize=6.6, color=RUST,
                arrowprops=dict(arrowstyle="-", lw=0.4, color=RUST))
    ax.annotate("0.28", xy=(1.56, 0.28), xytext=(1.95, 0.10), fontsize=6.6, color=AMBER,
                arrowprops=dict(arrowstyle="-", lw=0.4, color=AMBER))
    handles = [plt.Line2D([], [], color=c, ls=l, marker=m, ms=3, mfc="white", lw=1.2)
               for n, _, c, m, l in decks]
    ax.legend(handles, [n for n, _, _, _, _ in decks], loc="upper right",
              bbox_to_anchor=(1.0, 0.86), fontsize=6.0)
    clean(ax, grid=False)
    fig.savefig("fig/F2-static-margin.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F3
def f3():
    fig, ax = plt.subplots(figsize=(W1, 42 * MM))
    labels = ["75 kg\nas built\n(REF-BF-202)", "solid\naluminium", "200 kg\nas proposed", "solid\nsteel"]
    vals = [2122, 2700, 5659, 7850]
    cols = [GREEN, "white", RUST, "white"]
    bars = ax.bar(range(4), vals, width=0.55, color="white", edgecolor=INK, lw=0.6)
    for b, c in zip(bars, cols):
        if c != "white":
            b.set_facecolor(c)
    bars[2].set_hatch("///")
    for i, v in enumerate(vals):
        ax.annotate(f"{v:,}", (i, v), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=6.8)
    ax.set_xticks(range(4))
    ax.set_xticklabels(labels, fontsize=6.2)
    ax.set_ylabel("implied density, kg/m³")
    ax.set_ylim(0, 8800)
    ax.annotate("physically impossible", xy=(2, 4200), ha="center", fontsize=6.6, color=RUST)
    clean(ax, grid=True)
    fig.savefig("fig/F3-density.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F4
def f4():
    cal = json.load(open("calib-results.json"))
    grid = cal["kappa_grid"]
    fig, axs = plt.subplots(1, 3, figsize=(W2, 52 * MM))

    # (a) CEP vs guidance rate, by noise level
    ax = axs[0]
    for sg, col, mk, ls in ((0.5, TEAL, "s", (0, (5, 2))), (1.0, RUST, "o", "solid"),
                            (2.0, AMBER, "^", (0, (1, 1.5)))):
        pts = sorted([p for p in grid if p["sigma_deg_s"] == sg], key=lambda p: p["f_hz"])
        f = [p["f_hz"] for p in pts]
        c = [p["cep_m"] for p in pts]
        ax.plot(f, c, color=col, ls=ls, lw=1.2, marker=mk, ms=3.2, mfc="white", mew=0.7,
                label=f"σ = {sg} °/s")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks([50, 100, 250, 500])
    ax.set_xticklabels(["50", "100", "250", "500"])
    ax.minorticks_off()
    ax.set_xlabel("guidance rate, Hz"); ax.set_ylabel("CEP, m")
    ax.set_title("(a) noise response", loc="left", fontsize=7.2)
    ax.legend(loc="upper right", fontsize=6.0)
    clean(ax, grid=True)

    # (b) same data, both decks, showing the slope difference
    ax = axs[1]
    ax.set_xlabel("guidance rate, Hz"); ax.set_ylabel("CEP, m")
    for nm, pts, col, mk, ls, slope in (
            ("L0", [(50, 2.43), (200, 1.15), (500, 0.99)], RUST, "o", "solid", -0.44),
            ("L0.5-alt", [(50, 5.08), (200, 3.72), (500, 3.58)], AMBER, "^", (0, (1, 1.5)), -0.16)):
        xs = np.array([p[0] for p in pts], float); ys = np.array([p[1] for p in pts], float)
        ax.plot(xs, ys, color=col, ls=ls, lw=1.2, marker=mk, ms=3.2, mfc="white", mew=0.7,
                label=f"{nm}  (slope {slope:+.2f})")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks([50, 200, 500])
    ax.set_xticklabels(["50", "200", "500"])
    ax.minorticks_off()
    ax.set_title("(b) deck dependence", loc="left", fontsize=7.2)
    ax.legend(loc="lower left", fontsize=6.0)
    clean(ax, grid=True)

    # (c) the floor as a distribution over terminal phase
    ax = axs[2]
    fr = cal["floor_vs_rate"]
    for i, r in enumerate(fr):
        ax.plot([r["min_m"], r["max_m"]], [i, i], color=RULE, lw=3.2, solid_capstyle="butt", zorder=1)
        ax.plot(r["mean_m"], i, marker="o", ms=4, color=RUST, zorder=3, mfc="white", mew=0.8)
        ax.annotate(f"{r['max_m'] / r['min_m']:.1f}×", (r["max_m"], i), xytext=(4, 0),
                    textcoords="offset points", ha="left", va="center",
                    fontsize=5.8, color="#5a564d")
    ax.set_yticks(range(len(fr)))
    ax.set_yticklabels([f"{r['f_hz']}" for r in fr], fontsize=6.6)
    ax.set_ylabel("guidance rate, Hz")
    ax.set_xlabel("zero-noise residual, m")
    ax.set_xlim(0.15, 1.32)
    ax.set_title("(c) floor is a distribution", loc="left", fontsize=7.2)
    clean(ax, grid=True)
    fig.tight_layout(pad=0.4, w_pad=1.2)
    fig.savefig("fig/F4-kappa.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F5
def f5():
    mc = json.load(open("../gnc-phase1/mc-results.json"))
    bs = sorted(mc["bw_sweep"], key=lambda r: r["bw_scale"])
    fig, ax = plt.subplots(figsize=(W1, 44 * MM))
    x = [r["bw_scale"] for r in bs]
    y = [r["cep_m"] for r in bs]
    ax.plot(x, y, color=INK, lw=1.5, marker="o", ms=3.4, mfc="white", mew=0.8, zorder=3)
    ax.set_yscale("log")
    ax.set_xlabel("loop bandwidth, × design")
    ax.set_ylabel("CEP, m")
    for i in (0, 1, len(y) - 1):
        txt = f"{y[i]:.0f} m" if i != 1 else f"{y[i]:.2f} m"
        ax.annotate(txt, (x[i], y[i]), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=6.4)
    i = int(np.argmin(y))
    ax.axvspan(x[i] - 0.12, x[i] + 0.12, color=RULE, alpha=0.5, lw=0, zorder=0)
    ax.annotate("plateau", xy=(x[i], y[i] * 0.30), ha="center", fontsize=6.4, color="#5a564d")
    clean(ax, grid=True)
    fig.savefig("fig/F5-bandwidth.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F6
def f6():
    ab = json.load(open("../gnc-phase1/dispersion-ablation.json"))
    lo = sorted(ab["leave_one_out"], key=lambda r: r["max"], reverse=True)
    fig, ax = plt.subplots(figsize=(W1, 50 * MM))
    y = np.arange(len(lo))[::-1]
    names = [r["dropped"].replace("_", " ") for r in lo]
    ax.barh(y + 0.19, [r["max"] for r in lo], height=0.34, color="white", edgecolor=RUST,
            lw=0.6, hatch="///", label="max")
    ax.barh(y - 0.19, [r["cep"] for r in lo], height=0.34, color=TEAL, edgecolor=INK,
            lw=0.5, label="CEP")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=6.2)
    ax.set_xlim(0, 2.85)
    ax.set_xlabel("miss, m (all dispersions on, one removed)")
    ax.legend(loc="lower right", fontsize=6.2)
    clean(ax, grid=True)
    fig.savefig("fig/F6-attribution.png")
    plt.close(fig)


# ─────────────────────────────────────────────────────────── F7
def f7():
    tr = json.load(open("control-fix-traces.json"))
    fig, ax = plt.subplots(figsize=(W1, 46 * MM))
    style = [("as delivered", "#8a8578", "s", (0, (1, 1.4))),
             ("+ η feedforward", TEAL, "D", (0, (5, 2))),
             ("+ q̄ schedule", AMBER, "^", (0, (4, 1, 1, 1))),
             ("+ k_i × 4", RUST, "o", "solid")]
    for key, col, mk, ls in style:
        d = tr[key]
        ax.plot(d["t"], d["a"], color=col, ls=ls, lw=1.3, label=key)
        for tt in (2.0, 5.0):
            i = min(np.searchsorted(d["t"], tt), len(d["t"]) - 1)
            ax.plot(d["t"][i], d["a"][i], marker=mk, ms=3.0, color=col, mfc="white", mew=0.7)
    ax.axhline(100, color=INK, lw=0.5, ls=(0, (4, 2)))
    ax.annotate("command", xy=(11.4, 100), xytext=(0, 2), textcoords="offset points",
                fontsize=6.0, color="#5a564d", ha="right")
    ax.set_xlim(0.5, 12); ax.set_ylim(0, 128)
    ax.set_xlabel("time, s"); ax.set_ylabel("delivered / commanded, %")
    ax.legend(loc="upper left", fontsize=6.0, handlelength=2.6)
    clean(ax, grid=True)
    fig.savefig("fig/F7-fix-ladder.png")
    plt.close(fig)


if __name__ == "__main__":
    import os
    os.makedirs("fig", exist_ok=True)
    for fn in (f1, f2, f3, f4, f5, f6, f7):
        try:
            fn(); print(f"  {fn.__name__} ok")
        except Exception as e:
            print(f"  {fn.__name__} FAILED: {type(e).__name__}: {e}")
