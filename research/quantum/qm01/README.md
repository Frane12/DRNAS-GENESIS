# DRNAS QM-01 — Double slit

Educational, nonrelativistic, paraxial far-field model. The output is RESEARCH_ONLY, not an NHC-certified physical claim.

- Classical paintball illustration: two independent Gaussian clusters (separately scaled geometry).
- Coherent electron amplitudes: two equal rectangular slits, summed before squaring.
- Distinguishable paths: sum probabilities; no interference cross term.
- Deterministic Monte Carlo samples: 5000 hits per configuration by default.
- Numerical checks: normalization, positivity, symmetry, interference identity, destructive minima, path distinguishability, hit shape and phase shift.
- Regression tests: six valid parameter combinations, six invalid combinations, deterministic replay.

From the repository root:

```bash
python research/quantum/qm01/qm01_double_slit.py --out runs/qm01
python research/quantum/qm01/test_qm01.py
python drnas.py --file research/quantum/qm01/portfolio.json --out runs/qm01_portfolio --seconds 120
```

The portfolio includes QM01_DOUBLE_SLIT through the source-pinned research replay adapter, plus two exact matrix-inertia tasks representing ideal fully coherent and fully distinguishable paths. The matrix certificates, when successfully checked by the installed runtime, concern only the given matrices; the numerical replay is not a physical certificate. No full Schrodinger time evolution or detector hardware simulation is claimed.

Default geometry: 150 V electrons, 1 micrometre slit separation, 0.2 micrometre slit width, 1 m screen distance. The default nonrelativistic wavelength and fringe spacing are approximately 0.100 nm and 0.100 mm respectively. CSV outputs record discrete conditional probabilities and Monte Carlo hits in fringe-spacing units; the vertical screen coordinate used in a visualization is illustrative.

