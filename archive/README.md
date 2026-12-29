# Reproducibility archive

Code, aerodynamic decks and numerical results for the paper *"Wrong by a factor of 21: a unit-consistency audit
protocol for conceptual guided-vehicle design tools"*.

This archive is the material behind the paper's Data availability statement: the reference implementation, the
six-degree-of-freedom simulation, the aerodynamic decks and the JSON results behind every figure and table. The
manuscript is deposited separately and is not part of this archive.

## Contents

| Path | What it is |
| --- | --- |
| `gnc-phase1/` | the six-degree-of-freedom simulation (`sixdof.py`), the aerodynamic decks, the Monte-Carlo and design-lever sweeps and their results |
| `gnc-phase2/` | the reference implementation: `gnc-core.js`, the single-file browser bench `gnc-studio.html`, its template, the Node test suite and the reference vectors |
| `gnc-phase3/` | the calibration, sensitivity and figure scripts, and every JSON they produce |
| `gnc-audit-v0.2/` | the audit-protocol implementation (`gnc_ref.py`) and the test vectors it is checked against |
| `tools/manifest.py` | writes `MANIFEST.md` |
| `MANIFEST.md` | toolchain versions, seed conventions, command order, and the SHA-256 of every file above |

## Regenerating the results

```bash
cd gnc-phase1 && python3 -m pytest  # optional; the sim is exercised through phase 2 and 3
cd gnc-phase2 && node test-core.js   # 14 checks: deck, gains, step, miss, mixing, roll
cd gnc-phase3 && python3 calib.py    # zero-noise floor + kappa grid   (~6 min)
cd gnc-phase3 && python3 f12.py      # the mass sweep                  (~1 min)
cd gnc-phase3 && python3 sens.py     # the corner sweep                (~12 min)
cd gnc-phase3 && python3 figs.py     # F1-F7 from the JSONs
cd gnc-phase3 && python3 stats_errors.py   # CEP and exponent intervals, both floor fits
cd gnc-phase3 && python3 seed_sweep.py     # seed-to-seed reproducibility of the floor
cd gnc-phase3 && python3 floor_sensitivity.py  # the 1000 Hz row and the two floor families
cd gnc-audit-v0.2 && python3 gnc_ref.py    # 15/15 self-tests
python3 tools/manifest.py            # rewrite MANIFEST.md
```

No experiment draws from ambient entropy: every seed is a literal in the script and is listed in `MANIFEST.md`.

## Which JSON is behind what

| Paper item | File |
| --- | --- |
| Fig. 1, the 21x cascade | `gnc-phase1/mc-results.json`, `gnc-phase3/sens-results.json` |
| Fig. 2, static margin | `gnc-phase1/aero-deck-REF-BF-202.json` (+ `-ALT`) |
| Fig. 3, density | `gnc-phase1/design-search.json` |
| Fig. 4, the kappa measurement | `gnc-phase3/calib-results.json` |
| Fig. 5, bandwidth plateau | `gnc-phase1/stability-map.json` |
| Fig. 6, tail attribution | `gnc-phase3/control-fix-results.json` |
| Fig. 7, the fix ladder | `gnc-phase3/sens-results.json`, `control-fix-traces.json` |
| Tables 4.x, 5.x, 7.x | `design-levers.json`, `design-search.json`, `sens-results.json`, `f12-results.json` |
| Tables 6.x, the kappa fits and their intervals | `calib-results.json`, `stats-errors.json` |
| Table 9.1, the corner sweep | `sens-results.json` |
| Appendix B, the rating | `gnc-phase2/reference-vectors.json` |

## Two files that need a word of explanation

**`gnc-phase3/seed-sweep.json`** separates two quantities the paper used to conflate: the seed-to-seed
reproducibility of the phase-averaged floor (0.001 m) and the geometry-phase spread within one rate (0.34 m).

**`gnc-phase3/floor-sensitivity-1000hz.json`** adds a 1000 Hz guidance row at sigma = 1 deg/s, 150 shots, the same
seed convention as the grid. Two things a reader needs to know: the base integration step is 2 ms, so a 1000 Hz
guidance update requires dt = 1 ms (at the shipped step the guidance would silently clamp to 500 Hz, and the
clamped control run is in the file); and the floor is re-measured at that step, because the paper's own section 6.2
shows the floor is step-dependent. The file reports the de-floored exponent under two floor families, over five
rates and over the original four.

## What is not here

- **The manuscript.** Deposited separately; this archive does not contain it.
- **The audited calculator.** The tool the paper audits is not released, for the reason the paper states.
- **A second, out-of-sample audit.** None was performed.
