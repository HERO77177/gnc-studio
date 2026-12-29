"""F-12 closure: make mass consistent, then measure how much it was worth.

The defect: propellant flow was computed, then never used — the equations of
motion, the accelerometer and the gains all referenced take-off mass, while the
scheduled gains were sized at half-burn mass. The fix makes every reference in
one run point at the same live mass, behind a flag that defaults to off so the
published reference path stays bit-identical.

The measurement is a boost sweep, because the size of the error is set by how
much mass actually leaves: four motors, four propellant fractions, the same
10 m/s^2 lateral step. Frozen-mass and live-mass builds differ in one flag.
"""
import json, math, sys
from dataclasses import asdict
import numpy as np
sys.path.insert(0, "../gnc-phase1")
import sixdof as sf

S_REF = math.pi * 0.150 ** 2 / 4.0
BASE = sf.Config(); BASE.S_ref = S_REF; BASE.L_ref = 0.150
L0 = sf.Deck("aero-deck-REF-BF-202.json")


def cfg(**over):
    c = sf.Config(**{**asdict(BASE), **over})
    c.S_ref = S_REF; c.disp = BASE.disp
    return c


def run(cmd=10.0, **flags):
    c = cfg(sigma_los_deg_s=0.0, t_end=12.0, step_accel=(0.0, cmd, 0.0), **flags)
    c.disp = {k: 0.0 for k in c.disp}
    probe = []
    sf.simulate(c, L0, 1, seed=3, dispersions=False, probe=probe)
    a = np.array([p["a_y_meas"] for p in probe])
    m = np.array([p["mass_live"] for p in probe])
    q = np.array([p["qbar"] for p in probe])
    hit = np.where(a >= 0.9 * cmd)[0]
    return {"steady_pct": round(float(a[-1] / cmd * 100), 1),
            "peak_pct": round(float(a.max() / cmd * 100), 1),
            "t90_s": round(float(probe[hit[0]]["t"]), 2) if len(hit) else None,
            "mass_start": round(float(m[0]), 1), "mass_end": round(float(m[-1]), 1),
            "qbar_ratio": round(float(q[-1] / q[0]), 2)}


SWEEP = [(0, 0.00), (1500, 0.20), (3000, 0.25), (8000, 0.40)]
out = {"config": {"command_m_s2": 10.0, "t_end_s": 12.0, "controller": "eta + schedule + ki x4"},
       "sweep": []}
for thrust, prop in SWEEP:
    row = {"thrust_n": thrust, "prop_fraction": prop}
    row["frozen"] = run(thrust=thrust, prop_fraction=prop,
                        gain_schedule=True, eta_ff=True, ki_mult=4.0, mass_dynamics=False)
    row["live"] = run(thrust=thrust, prop_fraction=prop,
                      gain_schedule=True, eta_ff=True, ki_mult=4.0, mass_dynamics=True)
    row["delta_steady_pts"] = round(row["live"]["steady_pct"] - row["frozen"]["steady_pct"], 1)
    out["sweep"].append(row)

# the control case: mass dynamics must be a no-op when nothing burns
out["no_motor_live"] = run(thrust=0, prop_fraction=0.0, gain_schedule=True, eta_ff=True,
                           ki_mult=4.0, mass_dynamics=True)
json.dump(out, open("f12-results.json", "w"), indent=2)

print(f"{'T (N)':>6} {'prop':>5} {'m_end':>6} {'q/q0':>5} {'frozen':>7} {'live':>7} {'Δ pts':>6} {'peak f→l':>10}")
for r in out["sweep"]:
    print(f"{r['thrust_n']:6d} {r['prop_fraction']*100:4.0f}% {r['live']['mass_end']:6.1f} "
          f"{r['live']['qbar_ratio']:5.2f} {r['frozen']['steady_pct']:6.1f}% {r['live']['steady_pct']:6.1f}% "
          f"{r['delta_steady_pts']:+6.1f} {r['frozen']['peak_pct']:4.0f}→{r['live']['peak_pct']:.0f}")
print("no motor, live mass:", out["no_motor_live"]["steady_pct"], "% (must equal the constant-mass case)")
