"""One-at-a-time dispersion ablation: which error source sets the tail?"""
import json
from dataclasses import asdict, replace

import numpy as np

from sixdof import Config, Deck, simulate

N = 200
cfg = Config()
deck = Deck()

def run(keep):
    d = {k: 0.0 for k in cfg.disp}
    for k in keep:
        d[k] = cfg.disp[k]
    c = replace(cfg, disp=d)
    r = simulate(c, deck, N, seed=11)
    miss = np.asarray(r["miss"], dtype=float)
    return {
        "kept": "+".join(keep) if keep else "none",
        "cep": float(np.median(miss)),
        "p95": float(np.percentile(miss, 95)),
        "max": float(miss.max()),
        "sat": float(np.mean(r["sat_frac"])),
    }

names = list(cfg.disp)
rows = [run([])]
for k in names:
    rows.append(run([k]))
rows.append(run(names))

print(f"{'source':<26}{'CEP':>8}{'p95':>9}{'max':>9}{'sat':>7}")
for r in rows:
    print(f"{r['kept']:<26}{r['cep']:>8.2f}{r['p95']:>9.2f}{r['max']:>9.2f}{r['sat']:>7.2f}")

# contribution ranking: how much does removing one source (all others kept)
# shrink the p95 tail?
full = rows[-1]
print("\nleave-one-out on p95 (all sources on, minus one):")
loo = []
for k in names:
    keep = [n for n in names if n != k]
    r = run(keep)
    loo.append({"dropped": k, **r})
    print(f"  without {k:<12} p95 {r['p95']:>7.2f}  max {r['max']:>7.2f}")

json.dump({"n_runs": N, "one_at_a_time": rows, "leave_one_out": loo},
          open("dispersion-ablation.json", "w"), indent=1)
print("\nwrote dispersion-ablation.json")
