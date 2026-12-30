# GNC Studio

Reference implementation, six-degree-of-freedom simulation and reproducibility archive for a unit-consistency audit protocol for conceptual guided-vehicle design tools, by M. K. Gad.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25731624.svg)](https://doi.org/10.5281/zenodo.25731624)

**Live bench:** [gnc-studio.pages.dev](https://gnc-studio.pages.dev). The deployed page is the deposited `archive/gnc-phase2/gnc-studio.html` plus a credit line in the footer, the one CSS rule that styles it, and the Cloudflare Web Analytics beacon; nothing else differs, and the archive in this repository is unchanged.

## What this is

`archive/` is the reproducibility archive behind the paper, byte for byte as deposited on Zenodo (version 2.1, DOI above). It is the material behind the paper's data-availability statement:

- the reference implementation of the design bench: `gnc-core.js`, the single-file browser app `gnc-studio.html`, and the Node test suite that checks them
- the six-degree-of-freedom simulation and the aerodynamic decks: `sixdof.py`, `aero_deck.py`, `aero-deck-REF-BF-20*.json`
- the audit protocol and the vectors it is checked against: `gnc_ref.py`, `test-vectors.json`, `GNC-Audit-v0.2.md`
- the Monte-Carlo, calibration, sensitivity and figure scripts, and the JSON behind every figure and table
- `MANIFEST.md`: toolchain versions, seed conventions, command order and the SHA-256 of every file

The manuscript is deposited separately and is not part of this repository.

## How to run it

Requirements: Python 3.10 with NumPy, SciPy and Matplotlib, and Node 22 for the JavaScript tests. Nothing here needs installing.

To use the bench, open `archive/gnc-phase2/gnc-studio.html` in a browser. It is a self-contained single file.

Two quick checks that need no data:

```bash
cd archive/gnc-phase2 && node test-core.js        # 14 checks: deck, gains, step, miss, mixing, roll
cd archive/gnc-audit-v0.2 && python3 gnc_ref.py   # 15/15 self-tests
```

To regenerate the results and the figures, in the order the archive records:

```bash
cd archive/gnc-phase3 && python3 calib.py             # zero-noise floor and kappa grid (~6 min)
cd archive/gnc-phase3 && python3 f12.py               # the mass sweep (~1 min)
cd archive/gnc-phase3 && python3 sens.py              # the corner sweep (~12 min)
cd archive/gnc-phase3 && python3 figs.py              # figures F1-F7 from the JSON
cd archive/gnc-phase3 && python3 stats_errors.py      # CEP and exponent intervals, both floor fits
cd archive/gnc-phase3 && python3 seed_sweep.py        # seed-to-seed reproducibility of the floor
cd archive/gnc-phase3 && python3 floor_sensitivity.py # the 1000 Hz row and the two floor families
cd archive/gnc-phase2 && python3 build.py             # rebuild the app into build/gnc-studio.html (never the archive copy)
cd archive && python3 tools/manifest.py               # rewrite MANIFEST.md
```

No experiment draws from ambient entropy: every seed is a literal in the script and is listed in `MANIFEST.md`.

## What is in the tree

```text
.
├── README.md            this file
├── CITATION.cff         citation metadata
├── LICENSE              Apache License 2.0, for the code
├── LICENSE-docs         CC BY 4.0, for the documents and figures
└── archive/             the published archive, unmodified
    ├── README.md        the archive's own README: figure-to-JSON map, caveats
    ├── MANIFEST.md      toolchain, seeds, command order, SHA-256 of every file
    ├── gnc-audit-v0.2/  the audit protocol, its implementation and test vectors
    ├── gnc-phase1/      the 6-DOF simulation, aerodynamic decks, sweeps and their results
    ├── gnc-phase2/      the reference implementation, the browser bench and its tests
    ├── gnc-phase3/      calibration, sensitivity and figure scripts, and every JSON they produce
    └── tools/           manifest.py, which writes MANIFEST.md
```

`archive/README.md` maps each figure and table of the paper to the JSON file behind it, and explains the two result files that need a caveat.

## Citation

Concept DOI, always resolving to the latest version:

```bibtex
@software{gad_gnc_design_tools,
  author    = {Gad, M. K.},
  title     = {Conceptual guided-vehicle design tools: a unit-consistency audit protocol},
  version   = {2.1},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25731624},
  url       = {https://doi.org/10.5281/zenodo.25731624}
}
```

Version 2.1 itself is `10.5281/zenodo.25731625`. Machine-readable citation metadata is in `CITATION.cff`.

## Licence

Code is under the Apache License 2.0 (`LICENSE`); documents and figures are under CC BY 4.0 (`LICENSE-docs`). The Zenodo deposit of the archive carries CC BY 4.0.

ORCID: [0009-0000-9466-8746](https://orcid.org/0009-0000-9466-8746)
