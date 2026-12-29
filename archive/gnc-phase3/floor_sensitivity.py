#!/usr/bin/env python3
"""Add a 1000 Hz row to the kappa grid and re-fit the rate exponent under two floor families.

Same script (calib.py), same seed convention (seed = 1000 + 13 f_hz + 1000 sigma), same
150 shots per point, same phase-only dispersion for the floor.

Two floor families, both per rate, both subtracted in quadrature:
  F1  zero-noise CEP      -- the sigma = 0 row of the same grid (what the shipped code does)
  F2  zero-noise mean miss -- the geometry sweep of part_a2 (one run per offset, no dispersion)

Note on 1000 Hz: the base step is 2 ms, so guid_div = round(500/1000) = 0 clamps to 1 and the
"1000 Hz" row would silently be a 500 Hz row. A real 1000 Hz update needs dt = 1 ms, which is
what this script runs, and the floor is re-measured at that step because the floor is
step-dependent (paper section 6.2). The clamped variant is also run, as a control.

Writes floor-sensitivity-1000hz.json. Does not touch any other artefact.
"""
import json, math, sys
from dataclasses import asdict

import numpy as np

sys.path.insert(0, "../gnc-phase1")
import sixdof as sf
import calib as C

N = 150
NEW_F = 1000
RATES4 = (50, 100, 250, 500)
SIGMA = 1.0


def cep(xs):
    ys = sorted(float(x) for x in xs); n = len(ys); h = (n - 1) / 2.0
    return 0.5 * (ys[int(math.floor(h))] + ys[int(math.ceil(h))])


def run(f, sigma, dt, seed, disp):
    c = C.cfg(sigma_los_deg_s=sigma, t_end=14.0,
              guid_div=max(1, int(round(500 / f))), dt=dt)
    c.disp = dict(disp)
    r = sf.simulate(c, C.L0, N, seed=seed, dispersions=True)
    m = [float(x) for x in r["miss"]]
    return {"f_hz": f, "sigma_deg_s": sigma, "dt_s": dt, "seed": seed, "n": N,
            "cep_m": cep(m), "mean_m": float(np.mean(m)),
            "p95_m": float(np.percentile(m, 95)), "max_m": float(np.max(m)),
            "t_close_s": float(np.mean(r["t_close"]))}


def mean_miss_sweep(f, dt, offsets=(0, 1, 2, 3, 4, 5)):
    vals = []
    for dx in offsets:
        c = C.cfg(sigma_los_deg_s=0.0, t_end=14.0,
                  guid_div=max(1, int(round(500 / f))), dt=dt,
                  tgt_pos0=(5000.0 + dx, 250.0, -5000.0))
        c.disp = {k: 0.0 for k in c.disp}
        r = sf.simulate(c, C.L0, 1, seed=7, dispersions=False)
        vals.append(float(r["miss"][0]))
    return {"f_hz": f, "offsets": list(offsets), "miss_m": vals,
            "mean_m": float(np.mean(vals)), "min_m": float(np.min(vals)),
            "max_m": float(np.max(vals))}


def slope(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx; a = my - b * mx
    res = [y - (a + b * x) for x, y in zip(xs, ys)]
    dof = max(n - 2, 1); s2 = sum(r * r for r in res) / dof
    return b, math.sqrt(s2 / sxx)


def fit(rates, cep_by_rate, floor_by_rate):
    xs, ys, used = [], [], []
    for f in rates:
        fl = floor_by_rate[f]; cp = cep_by_rate[f]
        nz = math.sqrt(max(cp ** 2 - fl ** 2, 0.0))
        xs.append(math.log(f)); ys.append(math.log(nz))
        used.append({"f_hz": f, "cep_m": cp, "floor_m": fl, "noise_m": nz})
    b, se = slope(xs, ys)
    return {"b": b, "se": se, "n_points": len(rates),
            "sigma_from_half": (b + 0.5) / se, "points": used,
            "residual_ratio_1000_over_50": (used[-1]["noise_m"] / used[0]["noise_m"]) if len(used) > 1 else None}


def main():
    calib = json.load(open("calib-results.json"))
    grid = calib["kappa_grid"]
    cep1 = {g["f_hz"]: g["cep_m"] for g in grid if g["sigma_deg_s"] == SIGMA}
    cep0 = {g["f_hz"]: g["cep_m"] for g in grid if g["sigma_deg_s"] == 0.0}
    mm = {r["f_hz"]: r["mean_m"] for r in calib["floor_vs_rate"]}

    print("new row: 1000 Hz, sigma = 1 deg/s, dt = 1 ms")
    r1000 = run(NEW_F, SIGMA, 0.001, 1000 + NEW_F * 13 + int(SIGMA * 1000), C.PHASE_ONLY)
    print("  cep", round(r1000["cep_m"], 4), "mean", round(r1000["mean_m"], 4))
    print("new floor row: 1000 Hz, sigma = 0, dt = 1 ms")
    f1000 = run(NEW_F, 0.0, 0.001, 1000 + NEW_F * 13, C.PHASE_ONLY)
    print("  zero-noise cep", round(f1000["cep_m"], 4))
    print("new mean-miss sweep: 1000 Hz, dt = 1 ms, 6 offsets")
    m1000 = mean_miss_sweep(NEW_F, 0.001)
    print("  mean miss", round(m1000["mean_m"], 4))
    print("control: 1000 Hz label with the shipped 2 ms step (guidance clamps to 500 Hz)")
    ctl = run(NEW_F, SIGMA, 0.002, 1000 + NEW_F * 13 + int(SIGMA * 1000), C.PHASE_ONLY)
    print("  cep", round(ctl["cep_m"], 4))

    cep1[NEW_F] = r1000["cep_m"]; cep0[NEW_F] = f1000["cep_m"]; mm[NEW_F] = m1000["mean_m"]

    out = {"note": "1000 Hz needs dt = 1 ms; at the shipped 2 ms step the guidance clamps to 500 Hz",
           "n": N, "sigma_deg_s": SIGMA, "new_row": r1000, "new_floor_row": f1000,
           "new_mean_miss_sweep": m1000, "clamped_control": ctl,
           "floor_families": {
               "F1_zero_noise_cep": {str(f): cep0[f] for f in cep0},
               "F2_zero_noise_mean_miss": {str(f): mm[f] for f in mm}},
           "fits": {}}
    for name, floor in (("F1_zero_noise_cep", cep0), ("F2_zero_noise_mean_miss", mm)):
        out["fits"][name] = {
            "five_rates": fit(list(RATES4) + [NEW_F], cep1, floor),
            "four_rates": fit(list(RATES4), cep1, floor)}
    json.dump(out, open("floor-sensitivity-1000hz.json", "w"), indent=1)

    print("\n%-26s %8s %7s %8s %8s %10s" % ("floor family", "b", "se", "from-.5", "n", "r1000/r50"))
    for name in out["fits"]:
        for k in ("five_rates", "four_rates"):
            f = out["fits"][name][k]
            print("%-26s %8.4f %7.4f %8.2f %8d %10.3f" % (
                name + " " + k, f["b"], f["se"], f["sigma_from_half"], f["n_points"],
                f["residual_ratio_1000_over_50"] or float("nan")))


if __name__ == "__main__":
    main()
