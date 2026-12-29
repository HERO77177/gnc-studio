#!/usr/bin/env python3
"""Uncertainties for the calibration results, and the two floor models of §6.2.

Reads calib-results.json (which now carries per-shot misses), bootstraps the
CEP standard error at every grid point, puts an interval on both fitted
exponents and on the numerical floor, and refits the rate exponent under the
two candidate floor models: per-rate (what the paper uses) and constant 0.60 m.
Writes stats-errors.json. Deterministic: fixed seed, fixed resample count.
"""
import json, math, random

BOOT = 2000
SEED = 20261228
FLOOR_CONST = 0.60


def cep(xs):
    ys = sorted(xs)
    n = len(ys)
    h = (n - 1) / 2.0
    lo = int(math.floor(h))
    hi = int(math.ceil(h))
    return 0.5 * (ys[lo] + ys[hi])


def slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    res = [y - (a + b * x) for x, y in zip(xs, ys)]
    dof = max(n - 2, 1)
    s2 = sum(r * r for r in res) / dof
    se = math.sqrt(s2 / sxx) if sxx > 0 else float("nan")
    return b, se


def main():
    d = json.load(open("calib-results.json"))
    grid = d["kappa_grid"]
    rng = random.Random(SEED)

    pts = []
    for g in grid:
        miss = g["miss_m"]
        n = len(miss)
        boots = []
        for _ in range(BOOT):
            samp = [miss[rng.randrange(n)] for _ in range(n)]
            boots.append(cep(samp))
        boots.sort()
        lo = boots[int(0.025 * BOOT)]
        hi = boots[int(0.975 * BOOT)]
        pts.append({"f_hz": g["f_hz"], "sigma_deg_s": g["sigma_deg_s"], "n": n,
                    "cep_m": g["cep_m"], "cep_se_m": (hi - lo) / 3.92,
                    "cep_ci95_m": [lo, hi]})

    floor = d.get("floor", {})
    fvr = d.get("floor_vs_rate", [])
    fl_vals = [r.get("mean_m") or r.get("floor_m") for r in fvr] if fvr else []
    fl_vals = [v for v in fl_vals if v is not None]
    floor_se = None
    if len(fl_vals) > 1:
        m = sum(fl_vals) / len(fl_vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in fl_vals) / (len(fl_vals) - 1))
        floor_se = sd / math.sqrt(len(fl_vals))

    # per-rate floors actually used by calib.py (de-floored against the sigma=0 row)
    per_rate = {}
    for g in grid:
        if g["sigma_deg_s"] == 0.0:
            per_rate[g["f_hz"]] = g["cep_m"]

    def fit_floor(model):
        rows = []
        for f in sorted({g["f_hz"] for g in grid}):
            sub = [g for g in grid if g["f_hz"] == f and g["sigma_deg_s"] > 0]
            if not sub:
                continue
            fl = per_rate.get(f, FLOOR_CONST) if model == "per_rate" else FLOOR_CONST
            for g in sub:
                noise = math.sqrt(max(g["cep_m"] ** 2 - fl ** 2, 0.0))
                if noise > 0.5 * fl:
                    rows.append((g["f_hz"], math.log(g["sigma_deg_s"]), math.log(noise), g["sigma_deg_s"]))
        return rows

    def rate_exponent(rows, sigma):
        sel = sorted([r for r in rows if abs(r[3] - sigma) < 1e-9], key=lambda r: r[0])
        xs = [math.log(r[0]) for r in sel]
        ys = [r[2] for r in sel]
        if len(xs) < 2:
            return None
        b, se = slope(xs, ys)
        return {"slope": b, "se": se, "points": len(xs)}

    # floor: the mean over geometry offsets, with its own standard error
    fl_detail = []
    for r in fvr:
        vals = r.get("miss_m") or []
        if len(vals) > 1:
            m = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
            fl_detail.append({"f_hz": r["f_hz"], "mean_m": m, "sd_m": sd,
                              "se_m": sd / math.sqrt(len(vals)), "n": len(vals)})
    # noise exponent over the in-window range only (sigma 0.5 and 1.0), i.e. without
    # the saturated sigma = 2 point that the same section excludes from the window
    inwin = {}
    for f in sorted({g["f_hz"] for g in grid}):
        sel2 = [g for g in grid if g["f_hz"] == f and g["sigma_deg_s"] in (0.5, 1.0)]
        if len(sel2) != 2:
            continue
        fl = per_rate.get(f, FLOOR_CONST)
        nz = [(q["sigma_deg_s"], math.sqrt(max(q["cep_m"] ** 2 - fl ** 2, 0.0))) for q in sel2]
        nz.sort()
        if nz[0][1] > 0:
            inwin[str(f)] = {"slope": math.log(nz[1][1] / nz[0][1]) / math.log(nz[1][0] / nz[0][0]),
                             "noise_m": {str(a): b for a, b in nz}}

    out = {"floor_detail": fl_detail, "noise_exponent_in_window": inwin, "n_boot": BOOT, "seed": SEED, "points": pts,
           "floor_mean_m": (sum(fl_vals) / len(fl_vals)) if fl_vals else floor.get("mean_m"),
           "floor_se_m": floor_se, "floor_n": len(fl_vals),
           "floor_models": {}}
    for model in ("per_rate", "constant_0.60"):
        rows = fit_floor(model)
        sig = {}
        for s in (0.5, 1.0, 2.0):
            r = rate_exponent(rows, s)
            if r:
                sig[str(s)] = r
        out["floor_models"][model] = {"sigma_exponents": sig}
    json.dump(out, open("stats-errors.json", "w"), indent=1)
    print("wrote stats-errors.json")
    for p in pts:
        print(f"  f={p['f_hz']:>3} sig={p['sigma_deg_s']:.1f} cep={p['cep_m']:.3f} "
              f"+-{p['cep_se_m']:.3f} ({100*p['cep_se_m']/p['cep_m']:.1f}%)")
    print("floor", out["floor_mean_m"], "+-", floor_se, "n=", len(fl_vals))
    for d in fl_detail:
        print(f"  floor {d['f_hz']:>3} Hz mean {d['mean_m']:.3f} sd {d['sd_m']:.3f} se {d['se_m']:.3f} n={d['n']}")
    print("noise exponent in-window:", {k: round(v["slope"], 2) for k, v in inwin.items()})
    for k, v in out["floor_models"].items():
        print(k, {s: (round(x["slope"], 4), round(x["se"], 4)) for s, x in v["sigma_exponents"].items()})


if __name__ == "__main__":
    main()
