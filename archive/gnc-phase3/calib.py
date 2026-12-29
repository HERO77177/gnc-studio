#!/usr/bin/env python3
"""
calib.py — closes the four data gaps that block paper section 6.

A. True floor: zero noise, zero dispersion, no target manoeuvre, and with the
   1 g manoeuvre, so the floor can be measured rather than inferred.
B. kappa sweep: 4 guidance rates x 5 seeker-noise levels, dispersions strictly
   off, >= 120 shots per point. Fits the sigma exponent and the rate exponent
   AFTER subtracting the floor in quadrature.
C. eta feedforward: scale K_a by 1/eta and re-run the step. This is the
   before/after that section 7 needs.
D. Deck agnosticism: repeat the design point, the envelope and one kappa column
   on the alternative deck.

Run: python3 calib.py [--quick]
"""

import json
import math
import argparse
import sys
from dataclasses import asdict, replace

import numpy as np

sys.path.insert(0, "../gnc-phase1")
import sixdof as sf

S_REF_EXACT = math.pi * 0.150 ** 2 / 4.0
BASE = sf.Config()
BASE.S_ref = S_REF_EXACT
BASE.L_ref = 0.150

L0 = sf.Deck("aero-deck-REF-BF-202.json")
ALT = sf.Deck("aero-deck-REF-BF-202-ALT.json")


def cfg(**over):
    c = sf.Config(**{**asdict(BASE), **over})
    c.S_ref = S_REF_EXACT
    c.disp = BASE.disp
    return c


def stats(miss):
    return sf.cep_stats(np.asarray(miss))


def fit_slope(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y) & (y > 0)
    x, y = x[ok], y[ok]
    if len(x) < 2:
        return float("nan")
    lx, ly = np.log(x), np.log(y)
    return float((len(lx) * (lx * ly).sum() - lx.sum() * ly.sum())
                 / (len(lx) * (lx * lx).sum() - lx.sum() ** 2))


# ── A. the floor, measured ───────────────────────────────────────────────────
def part_a(n):
    out = {}
    for label, acc in (("no_manoeuvre", (0.0, 0.0, 0.0)), ("one_g", (0.0, 9.81, 0.0))):
        c = cfg(sigma_los_deg_s=0.0, tgt_acc=acc, t_end=14.0)
        c.disp = {k: 0.0 for k in c.disp}
        r = sf.simulate(c, L0, 1, seed=7, dispersions=False)
        out[label] = {"miss_m": float(r["miss"][0]), "t_close_s": float(r["t_close"][0])}
    # a floor is a numerical artefact: it should halve when dt halves
    c = cfg(sigma_los_deg_s=0.0, t_end=14.0)
    c.disp = {k: 0.0 for k in c.disp}
    for dt in (0.002, 0.001):
        # guid_div counts STEPS, so halving dt would also double the guidance
        # rate — two changes at once. Keep the rate pinned at 100 Hz.
        c2 = replace(c, dt=dt, guid_div=max(1, int(round(1.0 / (100.0 * dt)))))
        r = sf.simulate(c2, L0, 1, seed=7, dispersions=False)
        out[f"dt_{dt}"] = {"miss_m": float(r["miss"][0]),
                           "guidance_hz": 1.0 / (c2.dt * c2.guid_div)}
    return out


# ── A2. the floor as a function of guidance phase ────────────────────────────
def part_a2(rates=(50, 100, 250, 500), offsets=(0, 1, 2, 3, 4, 5)):
    """Zero noise, zero dispersion, three phase offsets of the initial geometry.

    A single zero-noise run gives one number; that number is where the discrete
    guidance update happens to land relative to closest approach, and it is not
    stable. Sweeping the phase shows the floor is a DISTRIBUTION, which changes
    how it may be subtracted.
    """
    rows = []
    for f in rates:
        vals, tg = [], []
        for dx in offsets:
            c = cfg(sigma_los_deg_s=0.0, t_end=14.0,
                    guid_div=max(1, int(round(500 / f))),
                    tgt_pos0=(5000.0 + dx, 250.0, -5000.0))
            c.disp = {k: 0.0 for k in c.disp}
            r = sf.simulate(c, L0, 1, seed=7, dispersions=False)
            vals.append(float(r["miss"][0]))
            tg.append(float(r["t_close"][0]))
        rows.append({"f_hz": f, "offsets": list(offsets), "miss_m": vals,
                     "mean_m": float(np.mean(vals)), "min_m": float(np.min(vals)),
                     "max_m": float(np.max(vals)), "spread_m": float(np.max(vals) - np.min(vals)),
                     "t_close_s": float(np.mean(tg))})
    return rows


# ── B. kappa sweep ───────────────────────────────────────────────────────────
PHASE_ONLY = {"mass": 0.0, "cn": 0.0, "ca": 0.0, "thrust": 0.0, "tau": 0.0,
              "gain": 0.0, "att_deg": 0.17, "misalign_m": 0.0015}


def part_b(n, rates=(50, 100, 250, 500), sigmas=(0.0, 0.5, 1.0, 2.0)):
    grid = []
    for f in rates:
        for s in sigmas:
            c = cfg(sigma_los_deg_s=s, t_end=14.0,
                    guid_div=max(1, int(round(500 / f))))
            # phase jitter ON, hardware spread OFF: the floor is a distribution
            # over guidance phase, so it must be averaged or it poisons any
            # single-run subtraction
            c.disp = dict(PHASE_ONLY)
            r = sf.simulate(c, L0, n, seed=1000 + f * 13 + int(s * 1000),
                            dispersions=True)
            st = stats(r["miss"])
            grid.append({"f_hz": f, "sigma_deg_s": s, "n": n,
                         "cep_m": st["cep_m"], "p95_m": st["p95_m"],
                         "max_m": st["max_m"], "t_close_s": float(np.mean(r["t_close"])),
                         # per-shot misses: without them no interval can be formed
                         "miss_m": [float(x) for x in r["miss"]]})
    return grid


def fit_grid(grid, floor, floor_by_rate=None):
    """De-floor in quadrature, then fit both exponents on what is left."""
    fbr = floor_by_rate or {}
    for g in grid:
        fl = fbr.get(g["f_hz"], floor)
        g["floor_m"] = fl
        g["noise_m"] = math.sqrt(max(g["cep_m"] ** 2 - fl ** 2, 0.0))
    usable = [g for g in grid if g["noise_m"] > 0.5 * g["floor_m"]]

    sig_rows = {}
    for f in sorted({g["f_hz"] for g in usable}):
        pts = [g for g in usable if g["f_hz"] == f]
        sig_rows[f] = {"slope": fit_slope([p["sigma_deg_s"] for p in pts],
                                          [p["noise_m"] for p in pts]), "points": len(pts)}

    f_rows = {}
    for s in sorted({g["sigma_deg_s"] for g in usable}):
        pts = [g for g in usable if g["sigma_deg_s"] == s]
        f_rows[s] = {"slope": fit_slope([p["f_hz"] for p in pts],
                                        [p["noise_m"] for p in pts]), "points": len(pts)}

    raw_f = {}
    for s in sorted({g["sigma_deg_s"] for g in grid}):
        pts = [g for g in grid if g["sigma_deg_s"] == s]
        raw_f[s] = fit_slope([p["f_hz"] for p in pts], [p["cep_m"] for p in pts])
    return {"usable_points": len(usable), "of": len(grid),
            "sigma_exponent": sig_rows, "rate_exponent_defloored": f_rows,
            "rate_exponent_raw": raw_f}


def kappa_at(grid, f, s, cfg_ref, floor):
    g = next(x for x in grid if x["f_hz"] == f and x["sigma_deg_s"] == s)
    tgo = g["t_close_s"]
    # the one normalisation constant lives in sixdof; deriving it here again is how
    # 600 and 680 came to disagree in 3.2, so assert the derivation against it
    vc = cfg_ref.v0 + abs(cfg_ref.tgt_vel0[0])
    assert abs(vc - sf.VC_REF_M_S) < 1e-9, (vc, sf.VC_REF_M_S)
    denom = cfg_ref.nav_ratio * vc * math.radians(s) * tgo ** 2
    return {"cep_m": g["cep_m"], "noise_m": g["noise_m"],
            "kappa_raw": g["cep_m"] / denom,
            "kappa_defloored": g["noise_m"] / denom, "t_go_s": tgo, "vc_m_s": vc}


# ── C. eta feedforward ───────────────────────────────────────────────────────
def part_c(eta):
    orig = sf.design_point_gains

    def run(scale, ki_scale=1.0):
        def patched(c, d):
            g = orig(c, d)
            if scale != 1.0:
                g = {**g, "K_a": g["K_a"] / scale}
            if ki_scale != 1.0:
                g = {**g, "k_i": g["k_i"] * ki_scale}
            return g
        sf.design_point_gains = patched
        try:
            c = cfg(sigma_los_deg_s=0.0, t_end=14.0, step_accel=(0.0, 50.0, 0.0))
            c.disp = {k: 0.0 for k in c.disp}
            probe = []
            sf.simulate(c, L0, 2, seed=3, dispersions=False, probe=probe)
            return probe
        finally:
            sf.design_point_gains = orig

    def summarise(probe):
        t = np.array([p["t"] for p in probe])
        a = np.array([p.get("a_y_meas", 0.0) for p in probe])
        cmd = 50.0
        i90 = np.argmax(a >= 0.9 * cmd) if np.any(a >= 0.9 * cmd) else None
        icross = np.argmax(a >= cmd) if np.any(a >= cmd) else None
        return {"peak_frac": float(a.max() / cmd),
                "steady_frac": float(a[-1] / cmd),
                "t_90_s": float(t[i90]) if i90 is not None else None,
                "t_cross_s": float(t[icross]) if icross is not None else None,
                "overshoot_pct": float((a.max() - cmd) / cmd * 100.0),
                "probe": probe}

    variants = {"baseline": summarise(run(1.0)),
                "K_a_over_eta": summarise(run(eta)),
                "k_i_x0.35": summarise(run(1.0, ki_scale=0.35)),
                "k_i_x0.15": summarise(run(1.0, ki_scale=0.15))}
    out = {"eta": eta}
    for k, v in variants.items():
        out[k] = v
    return out


# ── D. deck agnosticism ──────────────────────────────────────────────────────
def part_d(n):
    out = {}
    for name, deck in (("L0", L0), ("ALT", ALT)):
        c = cfg()
        g = sf.design_point_gains(c, deck)
        sm = (deck.at(np.array([g["mach"]]))["cma"][0] / -deck.at(np.array([g["mach"]]))["cn"][0])
        out[name] = {
            "design_mach": g["mach"], "qbar": g["qbar"],
            "omega_n": g["omega_n"], "bw": g["BW"],
            "K_q": g["K_q"], "K_a": g["K_a"], "k_alpha": g["k_alpha"], "k_i": g["k_i"],
            "sm_cal": float(sm),
            "cn_alpha": float(deck.at(np.array([g["mach"]]))["cn"][0]),
            "sm_curve": [{"M": float(m),
                          "sm": float(-deck.at(np.array([m]))["cma"][0]
                                      / deck.at(np.array([m]))["cn"][0])}
                         for m in deck.mach],
        }
        c1 = cfg(sigma_los_deg_s=0.0, t_end=14.0)
        c1.disp = {k: 0.0 for k in c1.disp}
        r = sf.simulate(c1, deck, 1, seed=7, dispersions=False)
        out[name]["ideal_miss_m"] = float(r["miss"][0])
    # kappa column on both decks, one rate, one sigma
    col = {}
    for name, deck in (("L0", L0), ("ALT", ALT)):
        pts = []
        for f in (50, 200, 500):
            c = cfg(sigma_los_deg_s=1.0, t_end=14.0, guid_div=max(1, round(500 / f)))
            c.disp = {k: 0.0 for k in c.disp}
            r = sf.simulate(c, deck, n, seed=4000 + f, dispersions=False)
            pts.append({"f_hz": f, "cep_m": stats(r["miss"])["cep_m"]})
        col[name] = {"points": pts,
                     "slope": fit_slope([p["f_hz"] for p in pts], [p["cep_m"] for p in pts])}
    out["kappa_column"] = col
    for d in (L0, ALT):
        pass
    neg = {name: [r for r in out[name]["sm_curve"] if r["sm"] <= 0.02] for name in ("L0", "ALT")}
    out["neutral_band"] = {k: (f"M {v[0]['M']:.2f}-{v[-1]['M']:.2f}" if v else "none")
                           for k, v in neg.items()}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n = 60 if args.quick else 150

    res = {}
    print("A. floor")
    res["floor"] = part_a(n)
    for k, v in res["floor"].items():
        print(f"   {k:14s} miss {v['miss_m']:.4f} m" + (f"  t {v['t_close_s']:.3f} s" if "t_close_s" in v else ""))
    res["floor_vs_rate"] = part_a2()
    floor = res["floor"]["one_g"]["miss_m"]
    print("   floor vs guidance phase:")
    for r in res["floor_vs_rate"]:
        print(f"     {r['f_hz']:3d} Hz  mean {r['mean_m']:.3f}  spread {r['spread_m']:.3f}"
              f"  [{r['min_m']:.3f}, {r['max_m']:.3f}]")

    print(f"B. kappa sweep ({n} shots/point, floor {floor:.3f} m)")
    grid = part_b(n)
    res["kappa_grid"] = grid
    # the phase-averaged floor at each rate is the sigma = 0 row of that rate
    floor_by_rate = {g["f_hz"]: g["cep_m"] for g in grid if g["sigma_deg_s"] == 0.0}
    fits = fit_grid(grid, floor, floor_by_rate)
    res["kappa_fits"] = fits
    print(f"   usable {fits['usable_points']}/{fits['of']} points after de-flooring")
    for f, v in fits["sigma_exponent"].items():
        print(f"   sigma exponent at {f:3d} Hz: {v['slope']:+.2f}  ({v['points']} pts)")
    for s, v in fits["rate_exponent_defloored"].items():
        print(f"   rate  exponent at {s:4.2f} deg/s: {v['slope']:+.2f} de-floored "
              f"({v['points']} pts) | raw {fits['rate_exponent_raw'][s]:+.2f}")
    res["kappa_example"] = kappa_at(grid, 100, 1.0, BASE, floor)

    g = sf.design_point_gains(cfg(), L0)
    sm = float(-L0.at(np.array([g["mach"]]))["cma"][0] / L0.at(np.array([g["mach"]]))["cn"][0])
    eta = 1.0 - sm / ((1.700 - 1.450) / 0.150)
    print(f"C. eta feedforward (eta = {eta:.3f})")
    res["eta"] = part_c(eta)
    fmt = lambda v: "none" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))
    print(f"   {'variant':16s} {'peak':>7} {'steady':>8} {'overshoot':>10} {'t90':>6} {'t_cross':>8}")
    for name, v in res["eta"].items():
        if name == "eta":
            continue
        print(f"   {name:16s} {fmt(v['peak_frac']):>7} {fmt(v['steady_frac']):>8}"
              f" {fmt(v['overshoot_pct']):>10} {fmt(v['t_90_s']):>6} {fmt(v['t_cross_s']):>8}")

    print("D. deck agnosticism")
    res["decks"] = part_d(n)
    for name in ("L0", "ALT"):
        d = res["decks"][name]
        print(f"   {name:3s} SM {d['sm_cal']:.2f} cal  C_Nα {d['cn_alpha']:6.2f}  "
              f"omega_n {d['omega_n']:6.2f}  ideal miss {d['ideal_miss_m']:.3f} m")
    print(f"   neutral band: {res['decks']['neutral_band']}")
    for name, v in res["decks"]["kappa_column"].items():
        print(f"   {name:3s} kappa column slope {v['slope']:+.2f}  "
              + "  ".join(f"{p['f_hz']}Hz:{p['cep_m']:.2f}" for p in v["points"]))

    json.dump(res, open("calib-results.json", "w"), indent=1, default=float)
    print("\nwrote calib-results.json")


if __name__ == "__main__":
    main()
