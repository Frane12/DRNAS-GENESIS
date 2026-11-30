# OSC09 — low-viscosity forced release stress test

Independent branch from main; does not change OSC07/08 or production.
Original incompressible periodic 3D Navier–Stokes, strict de-aliasing and Leray projection.
OSC06 forcing, amplitude 32, frequency 0.5, fixed phases 112.5 and 180 degrees,
force on [0,2], off (2,3.5]. Compare nu=1,0.1,0.01,0.001 and rest vs
deterministic solenoidal low-mode initial condition E=8, matched across grids.
Eight independent matrix jobs. For both phases run N=16, then select by
underresolution / upper-shell enstrophy and post-release peak ratios.
Refine N=24 with separate half-step test, then N=32 at the smaller CFL cap.
Audit energy/enstrophy/concentration balance, exact shear mode, force squared
integral, divergence, upper-shell enstrophy and sampled post-release BKM
integral. Compare Z, Z/E, local vorticity maxima and terminal values.
An upper-shell fraction <=1% and 2% refinement agreement are heuristic flags
only, not rigorous continuum error bounds. Retain unfavorable cases;
partial cases are never counted as completed. Per job 22 min overall,
17 min experiment subprocess, with artifact upload even on failure.
If insufficient resolution, next step is finer grids and independently
validated integration, not extrapolated regularity. Neither bounded finite
results nor numerical growth decide the global regularity conjecture.
