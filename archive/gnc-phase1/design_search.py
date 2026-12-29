"""Design search: what geometry actually maximises delivered lateral accel?

The closed form eta = 1 - SM/ell is correct but SM and ell are NOT independent:
x_AC is the lift-weighted mean of body AC and fin AC, so moving the fin aft
raises SM almost as fast as it raises the arm. The real lever is the fin's
share of total lift. This script searches geometry with the 6-DoF step test
as the objective, which is the only way to avoid another algebra error.
"""
import copy
import json
import tempfile

import numpy as np

import aero_deck
from sixdof import Config, Deck, step_test

BASE = copy.deepcopy(aero_deck.GEO)


def evaluate(span, x_fin, x_cg, body_len=2.000, cmd=50.0):
    aero_deck.GEO.update({
        "fin_exposed_span_m": span,
        "x_fin_ac_m": x_fin,
        "x_cg_m": x_cg,
        "body_length_m": body_len,
    })
    deck = aero_deck.build_deck()
    dck = deck["deck"]
    sm = np.array([r["SM_cal"] for r in dck])
    if sm.min() <= 0.15:                      # must stay stable everywhere
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(deck, fh)
        path = fh.name
    try:
        d = Deck(path)
    finally:
        pass
    cfg = Config()
    try:
        r = step_test(cfg, d, accel=(0.0, cmd, 0.0), t_end=3.0)
        rows = r if isinstance(r, list) else r["rows"]
    except Exception:
        return None
    last = rows[-1]
    achieved = max(row["a_y_meas"] for row in rows[-8:])   # settle-window peak
    delta = abs(last["delta_y_deg"])
    return {"span": span, "x_fin": x_fin, "x_cg": x_cg,
            "sm_design": float(sm[np.argmin(np.abs(np.array([q["M"] for q in dck]) - 1.56))]),
            "sm_min": float(sm.min()), "sm_max": float(sm.max()),
            "achieved": float(achieved), "frac": float(achieved / cmd),
            "delta_deg": delta}


aero_deck.GEO.update(BASE)
rows = []
print(f"{'span':>5}{'x_fin':>7}{'x_cg':>7}{'SM@1.56':>9}{'achieved':>10}{'frac':>7}{'delta':>7}")
for span in (0.09, 0.11, 0.13, 0.16, 0.18):
    for x_fin in (1.72, 1.80, 1.88):
        for x_cg in (1.40, 1.46, 1.52, 1.58):
            r = evaluate(span, x_fin, x_cg)
            if r is None:
                continue
            rows.append(r)
            print(f"{span:>5.2f}{x_fin:>7.2f}{x_cg:>7.2f}{r['sm_design']:>9.2f}"
                  f"{r['achieved']:>10.2f}{r['frac']:>7.2f}{r['delta_deg']:>7.1f}")

json.dump(rows, open("design-search.json", "w"), indent=1)
ok = [r for r in rows if 0.5 <= r["sm_design"] <= 1.05]
if ok:
    best = max(ok, key=lambda r: r["achieved"])
    print(f"\nbest with SM 0.5-1.05 cal: span {best['span']:.2f} "
          f"x_fin {best['x_fin']:.2f} x_cg {best['x_cg']:.2f} "
          f"-> SM {best['sm_design']:.2f}, {best['achieved']:.1f} m/s^2 "
          f"({best['frac']*100:.0f}% of 50)")
