"""Do the paper's conclusions survive the corner values it declares for itself?

The deck declares +-15 % on the normal-force slope; the vehicle data carry +-10 % on
mass and inertia; the actuator +-20 % on lag. A conclusion that flips at a corner is
not a conclusion.

PROTOCOL - and why it was rewritten. Each row is ONE DETERMINISTIC RUN: the corner is
applied as a multiplier on the axis itself (cfg.cn_mult = 1.15), not as a random draw.
The model therefore carries no stochastic input in this table and there is no scatter
to report. The previous version drew Gaussian dispersions from eight seeds per corner:
that answers a different question ("what does a population do"), made the nominal row
eight identical copies of itself (all dispersions zero), and produced +-15 % rows whose
spread was sampling noise around nominal rather than the corner itself - which is why
it reported a 1.7-point sensitivity where the corner is a 9-point one.
Shot-to-shot scatter is section 6.3's subject and is not mixed in here.

Two canaries are included so the reader can see the sweep is capable of moving at all:
actuator lag x4 (60 ms) and loop gain x2. Both leave the linear design point.
Runtime: ~1 minute.
"""
import json, math, sys
from dataclasses import asdict
sys.path.insert(0, "../gnc-phase1")
import sixdof as sf

S = math.pi * 0.150 ** 2 / 4
B = sf.Config(); B.S_ref = S; B.L_ref = 0.150
L0 = sf.Deck()

RUNGS = [("as delivered",  dict(eta_ff=False, gain_schedule=False, ki_mult=1.0)),
         ("+ eta",         dict(eta_ff=True,  gain_schedule=False, ki_mult=1.0)),
         ("+ q-bar",       dict(eta_ff=True,  gain_schedule=True,  ki_mult=1.0)),
         ("+ ki x4",       dict(eta_ff=True,  gain_schedule=True,  ki_mult=4.0)),
         ("+ ki x10",      dict(eta_ff=True,  gain_schedule=True,  ki_mult=10.0))]


def run(rung, prop=0.0, thrust_n=0.0, live=False, **mult):
    c = sf.Config(**{**asdict(B), **RUNGS[rung][1], **mult})
    c.S_ref = S
    c.sigma_los_deg_s = 0.0; c.t_end = 12.0
    c.step_accel = (0.0, 10.0, 0.0)
    c.prop_fraction = prop; c.thrust = thrust_n; c.mass_dynamics = live
    pr = []
    sf.simulate(c, L0, 1, seed=7, dispersions=False, probe=pr)
    return (round(pr[-1]["a_y_meas"] / 10.0 * 100.0, 1),
            round(max(p["a_y_meas"] for p in pr) / 10.0 * 100.0, 1))


CASES = [("nominal",                  {}),
         ("C_Na -15%",                {"cn_mult": 0.85}),
         ("C_Na +15%",                {"cn_mult": 1.15}),
         ("mass +10%",                {"mass_mult": 1.10}),
         ("mass -10%",                {"mass_mult": 0.90}),
         ("I_y +10%",                 {"iyy_mult": 1.10}),
         ("actuator lag +20%",        {"tau_mult": 1.20}),
         ("actuator lag x2 (30 ms)",  {"tau_mult": 2.00}),
         ("actuator lag x4 (canary)", {"tau_mult": 4.00}),
         ("loop gain x2 (canary)",    {"bw_scale": 2.0})]

out = {"protocol": "one deterministic run per corner, corner applied as a multiplier "
                   "on the axis; no stochastic input, so no scatter is reported",
       "rungs": [r[0] for r in RUNGS], "cases": {}, "f12": {}}

for label, m in CASES:
    res = [run(r, **m) for r in range(5)]
    out["cases"][label] = {"steady_pct": [x[0] for x in res],
                           "peak_pct": [x[1] for x in res]}
    ref = out["cases"]["nominal"]["steady_pct"]
    out["cases"][label]["delta_top_rung"] = round(res[4][0] - ref[4], 1)
    print(f"{label:26s} steady " + " ".join(f"{x0:7.1f}" for x0, _ in res) +
          f"   peak {res[4][1]:8.1f}")

for label, m in [("nominal", {}), ("thrust +10%", {"thrust_mult": 1.10}),
                 ("thrust -10%", {"thrust_mult": 0.90}),
                 ("actuator lag x2", {"tau_mult": 2.00})]:
    fz = run(3, prop=0.40, thrust_n=8000, live=False, **m)[0]
    lv = run(3, prop=0.40, thrust_n=8000, live=True, **(m | dict(mass_mult=m.get("mass_mult", 1.0))))[0]
    out["f12"][label] = {"frozen": fz, "live": lv, "delta": round(lv - fz, 1)}
    print(f"{label:26s} F-12 frozen {fz:6.1f}  live {lv:6.1f}  delta {lv-fz:+5.1f}")

json.dump(out, open("sens-results.json", "w"), indent=2)
print("\nwrote sens-results.json")
