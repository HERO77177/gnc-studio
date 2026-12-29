"""Two Phase-1 claims in section 4, re-derived so they are checkable from a file.

The paper says mass dominates geometry by roughly 3:1 and that moving the fin aft
costs control authority. Both statements were true of the Phase-1 search, but the
numbers quoted were a mixture of two different runs and one pairing that does not
exist in design-search.json. This script re-measures both levers with the SAME
objective and the SAME protocol, so the ratio means something:

  objective  : settle-window peak of a_y under a 50 m/s^2 lateral step, 3 s window
               (the Phase-1 objective, kept for comparability with the search)
  geometry   : the 18-point search already shipped in design-search.json
  mass       : the same airframe, mass swept over 45-105 kg

Runtime: ~20 s.
"""
import json
import numpy as np
import aero_deck
from sixdof import Config, Deck, step_test

CMD, T_END = 50.0, 3.0


def achieved(cfg, deck):
    r = step_test(cfg, deck, accel=(0.0, CMD, 0.0), t_end=T_END)
    rows = r if isinstance(r, list) else r["rows"]
    return max(row["a_y_meas"] for row in rows[-8:])


base = Deck("aero-deck-REF-BF-202.json")
masses = [45, 55, 65, 75, 85, 95, 105]
sweep = {}
for m in masses:
    c = Config(); c.mass = float(m)
    sweep[m] = round(achieved(c, base), 2)
print("mass sweep", sweep)

ref = sweep[75]
out = {"objective": f"settle-window peak of a_y, {CMD:.0f} m/s^2 lateral step, {T_END:.0f} s",
       "mass_sweep_kg": {str(k): v for k, v in sweep.items()},
       "mass_ratio": {"min": round(min(sweep.values()) / ref, 3),
                      "max": round(max(sweep.values()) / ref, 3)}}

search = json.load(open("design-search.json"))
ach = [r["achieved"] for r in search]
out["geometry_sweep"] = {"n": len(search), "min": min(ach), "max": max(ach),
                         "ratio": round(max(ach) / min(ach), 3),
                         "span_m": [min(r["span"] for r in search), max(r["span"] for r in search)],
                         "x_fin_m": [min(r["x_fin"] for r in search), max(r["x_fin"] for r in search)],
                         "x_cg_m": [min(r["x_cg"] for r in search), max(r["x_cg"] for r in search)]}

pair = {k: [r for r in search if abs(r["span"] - 0.18) < 1e-9 and abs(r["x_cg"] - 1.40) < 1e-9
            and abs(r["x_fin"] - k) < 1e-9][0] for k in (1.72, 1.88)}
out["fin_aft_pair"] = {"from": pair[1.72], "to": pair[1.88]}
json.dump(out, open("design-levers.json", "w"), indent=2)

print("mass ratio", out["mass_ratio"])
print("geometry ratio", out["geometry_sweep"]["ratio"])
print("fin aft pair", pair[1.72]["sm_design"], pair[1.72]["achieved"], "->",
      pair[1.88]["sm_design"], pair[1.88]["achieved"])
