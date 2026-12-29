#!/usr/bin/env python3
"""Seed-to-seed reproducibility of the numerical floor.

The floor table of §6.2 is a geometry sweep with one seed; that says how the
floor varies with terminal phase, not how reproducible it is. This runs the
same zero-noise, phase-dither-on configuration at 100 Hz under six seeds and
reports the CEP spread, which is the uncertainty the floor actually carries.
Writes seed-sweep.json.
"""
import json, math, sys

sys.path.insert(0, "../gnc-phase1")
import sixdof as sf

L0 = None
SEEDS = (101, 202, 303, 404, 505, 606)
N = 150
PHASE_ONLY = {"mass": 0.0, "cn": 0.0, "ca": 0.0, "thrust": 0.0, "tau": 0.0,
              "gain": 0.0, "att_deg": 0.17, "misalign_m": 0.0015}


def cep(xs):
    ys = sorted(float(x) for x in xs); n = len(ys); h = (n - 1) / 2.0
    return 0.5 * (ys[int(math.floor(h))] + ys[int(math.ceil(h))])


def main():
    global L0
    import calib as C
    L0 = C.L0
    res = {"n": N, "rates": {}}
    for f in (50, 100, 250, 500):
        out = []
        for s in SEEDS:
            c = C.cfg(sigma_los_deg_s=0.0, t_end=14.0,
                      guid_div=max(1, int(round(500 / f))))
            c.disp = dict(PHASE_ONLY)
            r = sf.simulate(c, L0, N, seed=s * f, dispersions=True)
            out.append({"seed": s * f, "cep_m": cep(r["miss"])})
        vals = [o["cep_m"] for o in out]
        m = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
        res["rates"][str(f)] = {"seeds": out, "mean_m": m, "sd_m": sd,
                                "se_m": sd / math.sqrt(len(vals)),
                                "min_m": min(vals), "max_m": max(vals),
                                "spread_m": max(vals) - min(vals)}
        print(f, {k: round(res["rates"][str(f)][k], 4) for k in ("mean_m", "sd_m", "se_m", "spread_m")})
    json.dump(res, open("seed-sweep.json", "w"), indent=1)


if __name__ == "__main__":
    main()
