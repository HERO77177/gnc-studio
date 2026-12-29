#!/usr/bin/env python3
"""Check the numbers quoted in §4–§7 (and §9) against the shipped artefacts.

Every row below is rebuilt from a JSON file in this directory and then searched
for, verbatim, in the manuscript. If an experiment is re-run and a number moves,
the paper no longer matches and this script fails the build. That is the point:
before it existed, make.sh rebuilt the figures and the .docx but could not tell
whether the prose still agreed with them.

Run from gnc-phase3/ (make.sh does):   python3 check_numbers.py
"""
from __future__ import annotations

import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE / "GNC-Paper-v2.1.md"

if not PAPER.exists():
    print("  SKIP  the manuscript is not in this archive: number, prose and citation checks skipped")
    print("        (they run against GNC-Paper-v2.1.md when it is present and give 58/58)")
    sys.exit(0)


def load(name, where=HERE):
    with open(pathlib.Path(where) / name) as fh:
        return json.load(fh)


def f(x, n=2):
    """Fixed-point, with the manuscript's typographic minus."""
    return f"{x:.{n}f}".replace("-", "\u2212")


def pct(x):
    return f"{x:.0f} %"


def flat(text):
    return re.sub(r"\s+", " ", text)


paper = flat(PAPER.read_text())

ref = load("../gnc-phase2/reference-vectors.json")
deck = load("../gnc-phase1/aero-deck-REF-BF-202.json")
stab = load("../gnc-phase1/stability-map.json")
calib = load("calib-results.json")
ctrl = load("control-fix-results.json")
f12 = load("f12-results.json")
f12c = load("f12-controller.json")
sens = load("sens-results.json")

g = ref["gains"]
row = min(deck["deck"], key=lambda r: abs(r["M"] - 1.56))
mach = stab["gains"]["mach"]
_cnd = float(__import__("numpy").interp(mach, [r["M"] for r in deck["deck"]],
                                        [r["C_N_delta"] for r in deck["deck"]]))
eta = 1 + _cnd * g["cma"] / (g["cmd"] * g["cn"])
env = stab["envelope"]

checks: list[tuple[str, str]] = []

# ── §4.4 the design point ────────────────────────────────────────────────────
qbar_txt = f"{g['qbar']:,.0f}".replace(",", " ")
checks.append((
    "§4.4 design point (deck row at M 1.56)",
    f"$C_{{N\\alpha}}$ = {g['cn']:.2f}, $C_{{m\\alpha}}$ = \u2212{abs(g['cma']):.2f}, "
    f"$C_{{m\\delta}}$ = {g['cmd']:.2f}, static margin {-round(g['cma'], 2) / round(g['cn'], 2):.3f} cal, "
    f"$\\bar q$ = {qbar_txt} Pa, short-period frequency {g['omega_n']:.2f} rad/s "
    f"and a design bandwidth of {g['BW']:.2f} rad/s",
))
checks.append(("§4.4 trim factor \u03b7", f"= {eta:.3f}$$"))
checks.append(("§4.4 bare slope repeated", f"against a bare $C_{{N\\alpha}}$ of {g['cn']:.2f}"))

# ── §5.3 the envelope ───────────────────────────────────────────────────────
checks.append(("§5.3 unstable fraction",
               f"| Fraction of grid flagged unstable | {env['unstable_fraction']*100:.1f} % |"))
checks.append(("§5.3 bandwidth range",
               f"| Design bandwidth across the grid | {env['bw_min']:.1f} \u2013 {env['bw_max']:.1f} rad/s |"))
checks.append(("§5.3 bandwidth spread",
               f"| Bandwidth spread | {env['bw_spread_ratio']:.1f}\u00d7 |"))

# ── §6.2 the zero-noise floor ───────────────────────────────────────────────
for r in calib["floor_vs_rate"]:
    checks.append((
        f"§6.2 floor table, {r['f_hz']:.0f} Hz",
        f"| {r['f_hz']:.0f} Hz | {r['mean_m']:.3f} m | {r['min_m']:.3f} \u2013 "
        f"{r['max_m']:.3f} | {r['spread_m']:.3f} |",
    ))
checks.append(("§6.2 floor, one g vs no manoeuvre",
               f"({calib['floor']['one_g']['miss_m']:.3f} m) than with no manoeuvre at all "
               f"({calib['floor']['no_manoeuvre']['miss_m']:.3f} m)"))

# ── §6.3 the exponents ──────────────────────────────────────────────────────
rf = calib["kappa_fits"]["rate_exponent_defloored"]

_st = load("stats-errors.json")
_pm = _st["floor_models"]["per_rate"]["sigma_exponents"]


def _with_se(key):
    return f"{f(rf[key]['slope'])} \u00b1 {_pm[key]['se']:.2f}"


checks.append(("§6.3 de-floored rate exponent",
               f"| exponent $\\partial\\ln\\text{{CEP}}/\\partial\\ln f$ | {_with_se('0.5')} | "
               f"**{_with_se('1.0')}** | {_with_se('2.0')} |"))
rr = calib["kappa_fits"]["rate_exponent_raw"]
checks.append(("§6.3 raw rate exponent",
               f"| raw (no de-flooring) | {f(rr['0.5'])} | {f(rr['1.0'])} | {f(rr['2.0'])} |"))
se = calib["kappa_fits"]["sigma_exponent"]
checks.append(("§6.3 noise exponent",
               "| $\\partial\\ln\\text{CEP}/\\partial\\ln\\sigma_\\lambda$ | "
               + " | ".join(f"+{se[k]['slope']:.2f}" for k in ("50", "100", "250", "500")) + " |"))
_inwin = _st["noise_exponent_in_window"]
checks.append(("§6.3 noise exponent over the in-window range",
               "| same, $\\sigma$ = 0.5 \u2192 1.0 °/s only | "
               + " | ".join(f"+{_inwin[k]['slope']:.2f}" for k in ("50", "100")) + " | \u2014 | \u2014 |"))

# ── §6.3 the window, and the 16 that belongs to the row outside it ──────────
grid = {(r["f_hz"], r["sigma_deg_s"]): r for r in calib["kappa_grid"]}
N, VC = 4.0, 680.0


def kappa(f_hz, sigma):
    r = grid[(f_hz, sigma)]
    return r["noise_m"] / (N * VC * (sigma * 3.141592653589793 / 180) * r["t_close_s"] ** 2)


k05, k20 = kappa(50, 0.5), kappa(50, 2.0)
checks.append(("§6.3 kappa rise across the noise grid",
               f"from ${k05*1e3:.1f}\\times10^{{-3}}$ at $\\sigma = 0.5$ \u00b0/s to "
               f"${k20*1e3:.1f}\\times10^{{-3}}$ at $\\sigma = 2$ \u00b0/s"))
checks.append(("§6.3 the 16 belongs to the \u03c3=2 row",
               f"runs from ${kappa(50,2.0)*1e3:.1f}\\times10^{{-3}}$ at 50 Hz to "
               f"${kappa(500,2.0)*1e4:.1f}\\times10^{{-4}}$ at 500 Hz"))
checks.append(("§6.3 the 2.5 inside the window",
               f"quantity spans {kappa(50,1.0)/kappa(500,1.0):.1f}\u00d7, from "
               f"${kappa(50,1.0)*1e3:.1f}\\times10^{{-3}}$ to ${kappa(500,1.0)*1e4:.1f}\\times10^{{-4}}$"))

# ── §7.3.4 the ladder ───────────────────────────────────────────────────────
NAMES = ["as delivered", "+ eta feedforward", "+ qbar schedule", "+ k_i x4", "+ k_i x10"]
LABELS = ["as delivered", "+ \u03b7 feedforward", "+ q\u0304 schedule", "+ k_i \u00d7 4", "+ k_i \u00d7 10"]
for name, label in zip(NAMES, LABELS):
    r = ctrl[name]
    checks.append((
        f"§7.3.4 ladder row, {label}",
        f"| {label} | {pct(r['peak'])} | {pct(r['t2'])} | {pct(r['t5'])} | "
        f"{pct(r['t10'])} | {pct(r['end'])} |",
    ))

# ── §7.4 F-12, tables 7.2 and 7.3 ───────────────────────────────────────────
for r in f12["sweep"]:
    thr = "0 kN" if r["thrust_n"] == 0 else f"{r['thrust_n']/1000:.1f} kN"
    prop = "\u2014" if r["prop_fraction"] == 0 else f"{r['prop_fraction']*100:.0f} %"
    d = r["delta_steady_pts"]
    checks.append((
        f"§7.4 table 7.2, {thr}",
        f"| {thr} | {prop} | {r['live']['mass_end']:.1f} kg | {r['live']['qbar_ratio']:.2f} | "
        f"{r['frozen']['steady_pct']:.1f} % | {r['live']['steady_pct']:.1f} % | "
        f"{('+' if d > 0 else '')}{f(d,1) if d else '0.0'} |",
    ))
b, fx = f12c["basic"], f12c["fixes"]
checks.append((
    "§7.4 table 7.3, basic loop",
    f"| Basic loop, no fixes | {b['frozen'][0]:.1f} % | {b['live'][0]:.1f} % | "
    f"**+{b['delta']:.1f}** | {b['frozen'][1]:.0f} % \u2192 {b['live'][1]:.0f} % |",
))
checks.append((
    "§7.4 table 7.3, fixed loop",
    f"| $\\eta$ + schedule + $k_i \\times 4$ | {fx['frozen'][0]:.1f} % | {fx['live'][0]:.1f} % | "
    f"\u2212{abs(fx['delta']):.1f} | {fx['frozen'][1]:.0f} % \u2192 {fx['live'][1]:.0f} % |",
))

# ── §9 table 9.1, the deterministic corner sweep ────────────────────────────
SENS = [("nominal", "nominal"), ("C_Na -15%", "$C_{N\\alpha}$ \u221215 %"),
        ("C_Na +15%", "$C_{N\\alpha}$ +15 %"), ("mass +10%", "mass +10 %"),
        ("mass -10%", "mass \u221210 %"), ("I_y +10%", "$I_y$ +10 %"),
        ("actuator lag +20%", "actuator lag +20 %"),
        ("actuator lag x2 (30 ms)", "actuator lag \u00d72 (30 ms)"),
        ("actuator lag x4 (canary)", "actuator lag \u00d74 *(canary)*"),
        ("loop gain x2 (canary)", "loop gain \u00d72 *(canary)*")]
nom = sens["cases"]["nominal"]["steady_pct"]
for key, label in SENS:
    v = sens["cases"][key]["steady_pct"]
    d = v[4] - nom[4]
    dt = "\u2014" if key == "nominal" else (f"{d:+.1f}".replace("-", "\u2212") if abs(d) >= 0.05 else "+0.0")
    checks.append((
        f"§9.1 corner row, {label}",
        ("| " + label + " | " + " | ".join(f"{x:.1f}" for x in v) + f" | {dt} |").replace("-", "\u2212"),
    ))

# ── §4.2 / §4.3 levers ─────────────────────────────────────────────────────
lev = load("design-levers.json", HERE.parent / "gnc-phase1")
checks.append(("§4.2 mass sweep, low end",
               f"from {lev['mass_sweep_kg']['45']:.1f} to {lev['mass_sweep_kg']['105']:.1f} m/s\u00b2"))
checks.append(("§4.2 geometry sweep, low end",
               f"from {lev['geometry_sweep']['min']:.1f} to {lev['geometry_sweep']['max']:.1f} m/s\u00b2"))
fa = lev["fin_aft_pair"]
checks.append(("§4.3 fin-aft pair, static margin",
               f"from {fa['from']['sm_design']:.2f} to {fa['to']['sm_design']:.2f} calibres"))
checks.append(("§4.3 fin-aft pair, delivered acceleration",
               f"from {fa['from']['achieved']:.1f} to {fa['to']['achieved']:.1f} m/s\u00b2"))

# ── the rating score, and the prose the numeric checks cannot see ───────────
# These seven exist because a green 42/42 once sat beside a stale headline in §1:
# the numeric assertions covered Tables 7-9 and nothing covered the sentences that
# summarise them, nor the score, which is computed in JavaScript.
import subprocess

SCORE_JS = """
const GNC = require('./gnc-core.js');
const st = {d:0.15,L:2.0,nose:0.45,mass:75,Iyy:24,Ixx:0.8,xCg:1.45,xFin:1.7,
            root:0.3,tip:0.12,span:0.18,nFin:4,v0:500,h0:5000,aMax:120,tau:0.015,guidHz:50};
const r = GNC.rate(st);
console.log(r.score.toFixed(2) + " " + r.grade + " " + r.derived.lagDeg.toFixed(1));
"""
out = subprocess.run(["node", "-e", SCORE_JS], cwd=HERE.parent / "gnc-phase2",
                     capture_output=True, text=True, check=True).stdout.split()
score, grade, lag = float(out[0]), out[1], float(out[2])

checks.append(("§8.3 reference score", f"{score:.2f}/100"))
checks.append(("§8.3 reference grade with its margin",
               f"(grade {grade}, {score - 85:.1f} above the boundary)"))
checks.append(("§8.3 phase lag", f"{lag:.1f}° of phase at the design bandwidth"))

# the prose headlines the numeric table cannot guard
checks.append(("§1 ladder sentence", "31 % \u2192 68 % \u2192 87 %\n\u2192 91 % of command"))
checks.append(("§7.3.4 headline", "**31 \u2192 68 \u2192 87 \u2192 91 %**"))
checks.append(("§7.3.4 5 s column", "the \u00d74 rung reaches 94 % at 5 s and 93 % at 10 s"))
checks.append(("§9.1 plateau spread", "by 0.3 and 0.8 at the $C_{N\\alpha}$ corners"))
checks.append(("App. B scoring formula", "s(x) = 100\\,(z_1 - x)/(z_1 - a_1)"))

# the strings that were stale elsewhere must be gone from the paper
for bad in ["31 % \u2192 69 %", "reaches 93 % at 5 s", "0.5 to 0.6 points below"]:
    checks.append(("stale string absent: " + bad, None))

# REVIEW-RESPONSE is what an external reviewer reads; it must not quote the old score
rr = (HERE / "REVIEW-RESPONSE.md").read_text() if (HERE / "REVIEW-RESPONSE.md").exists() else ""
checks.append(("REVIEW-RESPONSE quotes the current score", "85.21" if "85.21" in rr else "MISSING"))

# ── report ──────────────────────────────────────────────────────────────────
bad = 0
for name, needle in checks:
    if needle is None:                      # negative assertion: must be absent
        target = name.split(": ", 1)[1]
        ok = flat(target) not in paper
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
        if not ok:
            print(f"        stale string still in the paper: {target}")
            bad += 1
        continue
    ok = flat(needle) in paper
    print(f"  {'PASS' if ok else 'FAIL'}  {name}")
    if not ok:
        print(f"        paper does not contain: {flat(needle)}")
        bad += 1

# the old score may appear in the paper only where §8.3 explains the correction
n_old = paper.count("84.97")
print(f"  {'PASS' if n_old <= 2 else 'FAIL'}  84.97 appears only as the historical reading ({n_old}x)")
bad += 0 if n_old <= 2 else 1
n_rr = rr.count("84.97")
print(f"  {'PASS' if n_rr == 0 else 'FAIL'}  REVIEW-RESPONSE carries no stale score ({n_rr}x)")
bad += 0 if n_rr == 0 else 1

# ── citations, both ways (the failure mode this paper keeps producing) ──────
_raw = PAPER.read_text()
_body, _, _reflist = _raw.partition("# References")


def _cites(text):
    for _m in re.finditer(r"\[(\d+(?:\s*,\s*\d+)*)\]", text):
        if _m.start() and text[_m.start() - 1] == "$":   # a math interval, not a citation
            continue
        for _n in _m.group(1).split(","):
            yield int(_n)


_cited = set(_cites(_body))
_entries = {int(x) for x in re.findall(r"^\[(\d+)\]", _reflist, re.M)}
_extra = sorted(_cited - _entries)
_uncited = sorted(_entries - _cited)
_order = []
for _n in _cites(_body):
    if _n >= 6 and _n not in _order:
        _order.append(_n)
for _label, _ok, _detail in (
    ("every citation in the text has a reference entry", not _extra, _extra),
    ("every reference entry is cited in the text", not _uncited, _uncited),
    ("references [6]+ appear in citation order", _order == sorted(_order), _order),
):
    print(f"  {'PASS' if _ok else 'FAIL'}  {_label}" + ("" if _ok else f"   {_detail}"))
    bad += 0 if _ok else 1
n_cit = 3

print(f"\n  {len(checks) + n_cit - bad}/{len(checks) + n_cit} paper numbers match the shipped artefacts"
      f" (including {n_cit} citation checks)")
sys.exit(1 if bad else 0)
