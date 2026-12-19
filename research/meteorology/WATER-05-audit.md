# WATER-05 audit — synthetic holdout, not atmospheric validation

Six frozen seeds 52051–52056; smoke 52050. Domain 12×3×3 km, 900 s, constant-density moist Boussinesq prototype, staircase terrain, prescribed matched air flux on x boundaries; impermeable other air faces, prescribed top precipitation. Five water species, static enthalpy flux and WATER-02 saturation/phase adjustment; graph pressure projection and nonlinear upwind momentum. No full kinetic/total-energy audit, compressible dynamics, actual topography or calibrated microphysics.

24 frozen-design runs: coarse 16×4×8 (15 s) full, fixed flow, no imported precipitation; finer 32×8×16 (7.5 s) full as same-model reference. No calibration. Post-hoc: six coarse no-buoyancy runs and two 48×12×24 (5 s) full checks (wettest and driest reference cases). All 32 completed. Maximum water relative residual 4.9552e-16; simplified static enthalpy relative residual 7.0764e-13; face divergence 3.0670e-14 s^-1; minimum water 0.

MAE versus finer same-model reference:
- precipitation mm: fixed flow .00455566, full .00394481, no-import .00395741, no-buoyancy .00396354
- snow water equivalent mm: fixed flow .00279592, full .00223681, no-buoyancy .00231564
- peak updraft m/s: fixed flow .85188353, full .29992679, no-buoyancy .16770778

Full vs fixed flow wins precipitation 3/6 and peak updraft 6/6. Full vs no-buoyancy wins precipitation 4/6, peak updraft 2/6. Cannot attribute full-vs-fixed improvement solely to buoyancy. No demonstrated robust added value of imported precipitation in these short tests. Reference is not independent truth.

Third grid: seed 52052 precipitation .023089/.033564/.03600170 mm, peak w 5.4354/5.7873/5.72997 m/s. Seed 52056 precipitation .002277/.000128899/.000247655 mm, peak w 2.4415/2.5456/2.79285 m/s. Spatial convergence not established; dry case unstable in relative terms.

Y is a windowed FFT anomaly diagnostic on a masked box, not the exact R3 quantile identity; initial and final Y are grid sensitive (seed 52052 final coarse 8.65933, middle 20.45308, third 21.00548). No predictive-skill claim or tuning based on these outcomes.

Reproduce: python research/meteorology/water05.py --smoke; python research/meteorology/water05.py. Post-hoc runs: import run and parameters from water05; use run(parameters(seed),8,15.,'no_buoyancy') or run(parameters(seed),24,5.,'full'). Local original frozen source SHA256 f47bfd11db8b9bb80d35ed1ed22d8d8515668ec53e3da61d9ff58cbb373a6b20; import and output path portability changes after runs, identical smoke results. Local complete reproduction ZIP supplied separately; binary and raw logs not uploaded by this commit.

Real archived meteorological fields not retrieved in execution environment (DNS failure). Split 2012 is development data, not a blind test. Next: grid-consistent terrain representation, independent momentum/energy budget and real forecast/observation holdout; no proof-ledger changes, no merge to main.