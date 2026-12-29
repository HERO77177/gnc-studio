#!/usr/bin/env python3
"""
gen_alt_deck.py — an ALTERNATIVE aerodynamic deck for REF-BF-202, built from a
different derivation than the L0 surrogate, for the deck-agnosticism test.

FIDELITY TIER: L0.5-alt (analytic, different physics). This is NOT a solver
deck. VSPAERO and DATCOM are not available in this environment, so the point of
this file is narrower and must be stated precisely:

  it tests whether the paper's conclusions are properties of the vehicle or
  properties of one particular surrogate.

Where it differs from L0 — three documented physics changes, no fitting:

  1. Supersonic fin slope uses a finite-aspect-ratio linear result
        C_Nf = 2*pi*AR / (2 + sqrt(AR^2 (M^2-1) + 4))
     instead of 2-D Ackeret (4/beta). Ackeret over-predicts lift for a fin of
     AR = 0.86, because a low-aspect-ratio surface loses lift to spanwise
     relief that 2-D theory cannot see.

  2. The transonic band gets a PEAK (1.6x the incompressible slope at M = 1.05)
     instead of L0's flat plateau, which was explicitly a placeholder.

  3. Body normal-force slope rises ~25% through transonic (real bodies peak near
     M 1.1) and then decays, instead of being held at 2.0 for all Mach.

C_A and C_N_delta are carried over from L0 unchanged, deliberately: the test is
about lift distribution, and holding drag fixed keeps the comparison clean.
"""

import json
import math

SRC = "aero-deck-REF-BF-202.json"
DST = "aero-deck-REF-BF-202-ALT.json"

GEO = {
    "body_diameter_m": 0.150,
    "body_length_m": 2.000,
    "x_cg_m": 1.450,
    "x_fin_ac_m": 1.700,
    "fin_root_chord_m": 0.300,
    "fin_tip_chord_m": 0.120,
    "fin_exposed_span_m": 0.180,
    "n_fin": 4,
}
K_WB = 1.05
C_NA_BODY_INCOMP = 2.0
X_BODY_AC_FRAC = 0.45          # body aerodynamic centre as a fraction of length
M_PEAK = 1.05
PEAK_GAIN = 1.60               # transonic lift peak, times incompressible slope
PEAK_WIDTH = 0.30


def dg():
    d, L = GEO["body_diameter_m"], GEO["body_length_m"]
    s_ref = math.pi * d * d / 4.0
    cbar = 0.5 * (GEO["fin_root_chord_m"] + GEO["fin_tip_chord_m"])
    s_fin = cbar * GEO["fin_exposed_span_m"]
    ar = GEO["fin_exposed_span_m"] ** 2 / s_fin
    return {"s_ref": s_ref, "s_fin": s_fin, "ar": ar, "ratio": s_fin / s_ref,
            "x_body_ac": X_BODY_AC_FRAC * L, "d": d}


def cn_body(m):
    """Potential slope, transonic rise, supersonic decay. Documented, not fitted."""
    rise = 1.0 + 0.25 * math.exp(-((m - M_PEAK) / 0.25) ** 2)
    decay = 1.0 - 0.10 * max(0.0, m - 1.5)
    return C_NA_BODY_INCOMP * rise * max(decay, 0.75)


def cn_fin_pair(m, g):
    """Two pitch-plane fins, per rad, referenced to S_ref."""
    ar = g["ar"]
    incomp = 2.0 * math.pi * ar / (ar + 2.0)          # same subsonic anchor as L0

    if m <= 0.85:
        beta = math.sqrt(max(1.0 - m * m, 1e-9))
        slope = incomp / beta                          # Prandtl-Glauert, uncapped
    elif m >= 1.30:
        # finite-AR linear supersonic
        slope = 2.0 * math.pi * ar / (2.0 + math.sqrt(ar * ar * (m * m - 1.0) + 4.0))
    else:
        # transonic: a smooth peak, not a plateau
        peak = PEAK_GAIN * incomp
        t = (m - M_PEAK) / PEAK_WIDTH
        sup_edge = 2.0 * math.pi * ar / (2.0 + math.sqrt(ar * ar * (1.30 ** 2 - 1.0) + 4.0))
        if m <= M_PEAK:
            w = (m - 0.85) / (M_PEAK - 0.85)
            w = w * w * (3 - 2 * w)
            slope = (1 - w) * incomp / math.sqrt(max(1 - 0.85 ** 2, 1e-9)) + w * peak
        else:
            w = (m - M_PEAK) / (1.30 - M_PEAK)
            w = w * w * (3 - 2 * w)
            slope = (1 - w) * peak + w * sup_edge
    return 2.0 * slope * g["ratio"] * K_WB


def x_ac(cn_body_v, cn_fin_v, g):
    tot = cn_body_v + cn_fin_v
    return (cn_body_v * g["x_body_ac"] + cn_fin_v * GEO["x_fin_ac_m"]) / tot


def build():
    src = json.load(open(SRC))
    g = dg()
    arm = GEO["x_fin_ac_m"] - GEO["x_cg_m"]
    rows = []
    for r in src["deck"]:
        m = r["M"]
        cnb, cnf = cn_body(m), cn_fin_pair(m, g)
        cn = cnb + cnf
        ac = x_ac(cnb, cnf, g)
        sm = (ac - GEO["x_cg_m"]) / g["d"]
        rows.append({
            "M": m,
            "C_N_alpha": cn,
            "C_A": r["C_A"],                      # held fixed, see header
            "C_m_alpha": -cn * sm,
            "C_m_delta": r["C_m_delta"],          # held fixed, see header
            "C_N_delta": r["C_N_delta"],
            "static_margin_cal": sm,
            "x_ac_m": ac,
        })
    out = {
        "meta": {
            "vehicle": "REF-BF-202",
            "deck_id": "REF-BF-202-ALT",
            "fidelity_tier": "L0.5-alt (analytic, alternative derivation)",
            "is_solver_deck": False,
            "differences_from_L0": [
                "supersonic fin slope: finite-AR linear theory, not 2-D Ackeret",
                "transonic: smooth peak at M 1.05 instead of plateau",
                "body C_N_alpha: transonic rise and supersonic decay instead of constant 2.0",
                "C_A and C_N_delta carried over from L0 unchanged",
            ],
            "purpose": "test whether conclusions are properties of the vehicle or of one surrogate",
        },
        "deck": rows,
        "provenance": {
            "generator": "gen_alt_deck.py",
            "note": "Analytic surrogate. VSPAERO/DATCOM unavailable in this environment; "
                    "this deck changes the derivation, not the fidelity tier.",
            "constants": {"K_WB": K_WB, "C_NA_BODY_INCOMP": C_NA_BODY_INCOMP,
                          "M_PEAK": M_PEAK, "PEAK_GAIN": PEAK_GAIN, "X_BODY_AC_FRAC": X_BODY_AC_FRAC},
        },
    }
    json.dump(out, open(DST, "w"), indent=1)

    lo = min(rows, key=lambda r: r["static_margin_cal"])
    design = min(rows, key=lambda r: abs(r["M"] - 1.56))
    print(f"wrote {DST}  ({len(rows)} rows)")
    print(f"  design M {design['M']:.2f}: C_N_alpha {design['C_N_alpha']:.2f}  "
          f"SM {design['static_margin_cal']:.2f} cal  x_AC {design['x_ac_m']:.3f} m")
    print(f"  minimum SM {lo['static_margin_cal']:.2f} cal at M {lo['M']:.2f}")
    neg = [r for r in rows if r["static_margin_cal"] <= 0.02]
    if neg:
        print(f"  neutral or unstable from M {neg[0]['M']:.2f} to M {neg[-1]['M']:.2f}")


if __name__ == "__main__":
    build()
