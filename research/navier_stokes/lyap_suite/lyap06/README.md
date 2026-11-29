# LYAP06 — DRNAS-MATH v0.1 (research DSL)

Bounded JSON grammar represents F = E^p Z^q exp(c sqrt(E)/nu), with p,q,c rational, q>0, c>=0 and bounded coefficients. No eval or arbitrary code execution. Scope: initial derivatives of unforced smooth solenoidal finite Fourier fields on the fixed 2pi torus; not a time-evolution proof.

Run: python research/navier_stokes/lyap_suite/lyap06/lyap06.py
Tests: python research/navier_stokes/lyap_suite/lyap06/test_lyap06.py

Local default seed 41206: 100 development fields cross-checked against independent Fourier advection; 164 adversarial fields (including interacting triads); 160 reserved holdout fields. c=0,4/25,1/5 refuted with rational witnesses; c=1/4 not refuted on finite panels. Eight unit tests passed, including tamper tests (also rehashed malicious witnesses), seed replay, malformed grammar and solenoidality. Separate prior audit_math pressure/vorticity implementation cross-checked eight fresh fields locally, 8/8. No claim promotion or proof memory. Holdout is not a proof; new seeds and multi-triad fields may refute candidate. The search currently changes coefficients within a fixed grammar, not arbitrary expressions or arbitrary research strategy. The main controller/NHC registration and full CI are pending. Source and test Git blobs match executed local files.
