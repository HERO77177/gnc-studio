#!/usr/bin/env python3
"""
aero_deck.py — Aero deck generator for the Phase-1 reference geometry.

FIDELITY TIER: L0 (analytic surrogate). This is NOT a validated aero solution.
It exists so the 6-DoF and Monte Carlo harness can be developed, tested and
version-controlled today; the numbers get replaced by an L2 deck (VSPAERO) or
L1 (DATCOM) without touching any downstream code, because the interface is a
table of coefficients vs Mach.

Every coefficient here is derived FROM THE GEOMETRY, so the set is
internally consistent by construction — unlike the v1 input set, which mixed a
geometry-derived static margin with independent C_m_alpha and C_m_delta values
that implied a different airframe (see `consistency_audit` in the output).

Method, per coefficient:
  C_N_alpha  body  : slender-body theory, 2.0 /rad referenced to body area
  C_N_alpha  fins  : subsonic  finite-wing lift slope (Helmbold/DATCOM form)
                     supersonic linear theory, 4/beta per rad per fin
                     transonic    : PLATEAU (placeholder, band flagged)
  x_AC             : force-weighted centroid of body and fin contributions
  C_m_alpha        : -C_N_alpha * SM                  (exact, by definition)
  C_m_delta        : -C_N_delta * (x_fin - x_CG)/L_ref
  C_A              : friction+form floor + wave drag above M_crit

Replacement procedure (O-4) is embedded in the output under
`replacement_procedure`.

Run: python3 aero_deck.py
"""

from __future__ import annotations

import json
import math

# ─────────────────────────────────────────────────────────────────────────────
# REFERENCE GEOMETRY — "REF-BF-200": fin-stabilised, 4-fin cruciform, ogive nose
# Sized to ~1 caliber static margin, a conventional value for a fin-stabilised
# uncrewed testbed in this mass class.
# ─────────────────────────────────────────────────────────────────────────────
GEO = {
    "name": "REF-BF-202",
    "body_diameter_m": 0.150,
    "body_length_m": 2.000,
    "nose_length_m": 0.450,          # tangent ogive
    "x_cg_m": 1.450,                 # unchanged from REF-BF-200 (rev D rejected)
    "x_fin_ac_m": 1.700,             # unchanged from REF-BF-200 (rev D rejected)
    "fin_root_chord_m": 0.300,
    "fin_tip_chord_m": 0.120,
    "fin_exposed_span_m": 0.180,     # per side, so total span = d + 2*span
    "n_fin": 4,
    "mass_kg": 75.0,
    "I_yy_kgm2": 24.0,               # ~ m*(0.08 L^2), slender rod
    "I_xx_kgm2": 0.80,
}

# Fixed modelling constants (documented, not fitted)
C_NA_BODY = 2.0          # /rad, slender body of revolution
K_WB = 1.05              # wing-body interference on fin lift
K_FIN_EFFECTIVENESS = 1.0
C_MQ = -12.0             # /rad, pitch damping (typical, constant)
C_LP = -2.0              # roll damping
C_BASE_FRICTION = 0.22   # C_A floor: skin friction + base drag
C_WAVE_SLOPE = 0.13      # C_A rise per unit Mach above M_crit
M_CRIT = 0.88
# Compressibility caps. Linear theory is singular at M=1 (both P-G and Ackeret),
# so the slope is capped at physically-observed overshoot factors and blended
# with a smoothstep across the band. Without this the deck returns 29/rad at
# M=1.2 and a static margin of 1.5 cal, neither of which any real fin produces.
COMPRESS_CAP_SUB = 1.50  # max P-G amplification, subsonic
COMPRESS_CAP_SUP = 2.00  # max Ackeret amplification, supersonic
M_BLEND_LO, M_BLEND_HI = 0.90, 1.30
M_LO, M_HI = M_BLEND_LO, M_BLEND_HI   # transonic band flagged as low-confidence
MACH_GRID = [round(0.30 + 0.05 * i, 2) for i in range(75)]   # 0.30 .. 4.00


def derived_geometry() -> dict:
    g = GEO
    s_ref = math.pi * g["body_diameter_m"] ** 2 / 4.0
    s_fin = 0.5 * (g["fin_root_chord_m"] + g["fin_tip_chord_m"]) * g["fin_exposed_span_m"]
    ar = g["fin_exposed_span_m"] ** 2 / s_fin
    return {
        "S_ref_m2": s_ref,
        "S_fin_exposed_m2": s_fin,
        "fin_aspect_ratio": ar,
        "total_span_m": g["body_diameter_m"] + 2 * g["fin_exposed_span_m"],
        "fin_area_ratio": s_fin / s_ref,
        "moment_arm_m": g["x_fin_ac_m"] - g["x_cg_m"],
        "fineness": g["body_length_m"] / g["body_diameter_m"],
    }


def cn_alpha_fins_pairs(m: float, dg: dict) -> float:
    """Normal-force slope of the two pitch-plane fins, per rad, ref S_ref.

    Subsonic branch uses the finite-wing slope with a Prandtl-Glauert
    compressibility factor capped at COMPRESS_CAP_SUB; the supersonic branch
    uses Ackeret (4/beta) capped at COMPRESS_CAP_SUP. The two are joined with a
    smoothstep over [M_BLEND_LO, M_BLEND_HI] so the deck is C1-continuous —
    a discontinuous deck silently corrupts gain scheduling downstream.
    """
    ratio = dg["fin_area_ratio"] * K_WB * K_FIN_EFFECTIVENESS
    ar = dg["fin_aspect_ratio"]
    incomp = 2.0 * math.pi * ar / (ar + 2.0)          # Helmbold finite wing

    mc = min(m, 0.999)                                 # avoid division by zero
    sub = incomp * min(1.0 / math.sqrt(max(1.0 - mc ** 2, 1e-9)), COMPRESS_CAP_SUB)
    beta = math.sqrt(max(m ** 2 - 1.0, 1e-9))
    sup = min(4.0 / beta, incomp * COMPRESS_CAP_SUP)  # Ackeret, capped

    if m <= M_BLEND_LO:
        slope = sub
    elif m >= M_BLEND_HI:
        slope = sup
    else:
        t = (m - M_BLEND_LO) / (M_BLEND_HI - M_BLEND_LO)
        w = t * t * (3.0 - 2.0 * t)                    # smoothstep
        slope = (1.0 - w) * sub + w * sup
    return 2.0 * slope * ratio


def axial_force(m: float) -> float:
    if m <= M_CRIT:
        return C_BASE_FRICTION
    return C_BASE_FRICTION + C_WAVE_SLOPE * (m - M_CRIT) ** 0.8


def build_deck() -> dict:
    dg = derived_geometry()
    s_ref, l_ref = dg["S_ref_m2"], GEO["body_diameter_m"]
    x_body_ac = 0.45 * GEO["body_length_m"]
    rows = []
    for m in MACH_GRID:
        cn_fin = cn_alpha_fins_pairs(m, dg)
        cn_a = C_NA_BODY + cn_fin
        # force-weighted aerodynamic centre
        x_ac = (C_NA_BODY * x_body_ac + cn_fin * GEO["x_fin_ac_m"]) / cn_a
        sm = (x_ac - GEO["x_cg_m"]) / l_ref
        cm_a = -cn_a * sm                       # exact by definition of SM
        # control effectiveness: fin force acting at the fin AC about the CG
        cn_delta = cn_fin * 0.90 * K_FIN_EFFECTIVENESS
        cm_d = -cn_delta * dg["moment_arm_m"] / l_ref
        rows.append({
            "M": m,
            "C_N_alpha": round(cn_a, 4),
            "C_A": round(axial_force(m), 4),
            "C_m_alpha": round(cm_a, 4),
            "C_m_delta": round(cm_d, 4),
            "C_N_delta": round(cn_delta, 4),
            "x_AC_m": round(x_ac, 4),
            "SM_cal": round(sm, 3),
            "fidelity": "plateau_placeholder" if M_LO <= m <= M_HI else "linear_theory",
        })
    return {
        "schema": "aero-deck/1.0",
        "geometry": GEO,
        "derived_geometry": {k: round(v, 5) for k, v in dg.items()},
        "reference": {"S_ref_m2": s_ref, "L_ref_m": l_ref,
                      "moment_reference": "CG at x=%.3f m from nose" % GEO["x_cg_m"]},
        "modelling_constants": {
            "C_NA_BODY": C_NA_BODY, "K_WB": K_WB, "C_MQ": C_MQ, "C_LP": C_LP,
            "C_BASE_FRICTION": C_BASE_FRICTION, "C_WAVE_SLOPE": C_WAVE_SLOPE,
            "M_CRIT": M_CRIT, "transonic_band": [M_LO, M_HI],
        },
        "provenance": {
            "fidelity_tier": "L0-analytic-surrogate",
            "valid_for": "numerical harness development, sensitivity trends, "
                         "qualitative stability maps",
            "not_valid_for": "absolute accuracy claims, publication figures of "
                             "coefficient magnitude, M in [0.90, 1.30]",
            "uncertainty_estimate": "±15 % on slopes, ±30 % on C_A (engineering judgement)",
            "replace_before": "a solver deck (VSPAERO/DATCOM) or tunnel data",
        },
        "replacement_procedure": [
            "1. Export the GEO block to a .vsp3 via OpenVSP's API (openvsp) or by hand.",
            "2. Run VSPAERO: sweep M = 0.3..4.0, alpha = 0..8 deg, delta = 0..20 deg.",
            "3. Fit C_N_alpha(M), C_m_alpha(M), C_m_delta(M) by central differences",
            "   at alpha = 0, delta = 0; take C_A at alpha = 0.",
            "4. Emit the SAME schema (this JSON), set fidelity_tier = 'L2-VSPAERO'.",
            "5. Re-run sixdof.py unchanged; diff mc-results.json against this deck.",
        ],
        "deck": rows,
    }


def consistency_audit(deck: dict) -> dict:
    """Compare the geometry-derived airframe against the v1 input set."""
    near = min(deck["deck"], key=lambda r: abs(r["M"] - 1.56))
    sm_geom = near["SM_cal"]
    cn = near["C_N_alpha"]
    v1 = {"C_N_alpha": 12.5, "C_m_alpha": -8.5, "C_m_delta": -3.2,
          "SM_from_geometry_cal": (1.35 - 1.20) / 0.15,
          "SM_from_coefficients_cal": 8.5 / 12.5}
    return {
        "reference_condition": f"M = {near['M']}",
        "derived": {"C_N_alpha": cn, "C_m_alpha": near["C_m_alpha"],
                    "C_m_delta": near["C_m_delta"], "SM_cal": sm_geom},
        "v1_inputs": v1,
        "inconsistencies": {
            "SM_geometry_vs_SM_coefficients_cal": round(
                v1["SM_from_geometry_cal"] - v1["SM_from_coefficients_cal"], 3),
            "C_m_delta_ratio_derived_over_v1": round(near["C_m_delta"] / v1["C_m_delta"], 2),
            "C_N_alpha_ratio_derived_over_v1": round(cn / v1["C_N_alpha"], 2),
        },
        "finding": "F-10: the v1 input set is over-determined. Its geometry implies "
                   "SM = 1.00 cal while its own C_m_alpha/C_N_alpha ratio implies "
                   "0.68 cal, and its C_m_delta is ~5x too small for a fin at the "
                   "stated arm. Three different airframes in one parameter set.",
    }


if __name__ == "__main__":
    deck = build_deck()
    deck["consistency_audit"] = consistency_audit(deck)

    print(f"{'M':>5} {'C_Na':>8} {'C_A':>7} {'C_ma':>8} {'C_md':>8} {'x_AC':>7} {'SM':>7}  note")
    for r in deck["deck"]:
        if r["M"] in (0.3, 0.6, 0.85, 1.0, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0):
            note = "PLACEHOLDER" if r["fidelity"] == "plateau_placeholder" else ""
            print(f"{r['M']:>5.2f} {r['C_N_alpha']:>8.3f} {r['C_A']:>7.3f} "
                  f"{r['C_m_alpha']:>8.3f} {r['C_m_delta']:>8.3f} {r['x_AC_m']:>7.3f} "
                  f"{r['SM_cal']:>7.3f}  {note}")

    with open("aero-deck-REF-BF-202.json", "w") as fh:
        json.dump(deck, fh, indent=2)

    au = deck["consistency_audit"]
    print("\n  consistency audit ── derived vs v1 inputs")
    print(f"    derived  SM {au['derived']['SM_cal']:.2f} cal  "
          f"C_Nalpha {au['derived']['C_N_alpha']:.2f}  "
          f"C_mdelta {au['derived']['C_m_delta']:.2f}")
    print(f"    v1       SM {au['v1_inputs']['SM_from_geometry_cal']:.2f} cal (geom) vs "
          f"{au['v1_inputs']['SM_from_coefficients_cal']:.2f} cal (coeffs)")
    print(f"    C_m_delta derived/v1 = {au['inconsistencies']['C_m_delta_ratio_derived_over_v1']:.1f}x")
    print("\n  wrote aero-deck-REF-BF-202.json")
