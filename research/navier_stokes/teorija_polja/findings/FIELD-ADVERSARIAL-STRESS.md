# Adversarial stress: deliberately maximize initial enstrophy growth

11 Dec 2026. Finite periodic, unforced, incompressible NS, L=2pi, volume averages, initial G=144, zero mean, nu=.0005. Four random solenoidal Fourier fields supported on |k|<=6 optimized for I-nu P on the fixed-G sphere with preconditioned projected gradient and monotone line search (35 iterations). This is a finite-dimensional local optimization, not a proof of globally worst initial data. Gradient finite-difference relative discrepancy <4.5e-10. Seed 3 selected: objective .0539379 -> 1254.01218045. Other optimized objectives 1252.6770,1236.5090,1231.6212. Identical Fourier initial data padded to each DNS resolution. Strict 2/3 cut, full nonlinear RK4, no external forcing or intervention.

## Completed local pilot, T=.1
N / dt / G(T) / loss of E (%) / W(T)/W0 / near-cut enstrophy fraction / omitted nonlinear RHS L2 fraction:
32 / .0025 / 551.7648937 / .1594373 / 3.82559149 / .2884410 / .40609725
48 / .0025 / 616.8430522 / .1663656 / 4.27650582 / .1909749 / .36440177
48 / .00125 / 616.8808553 / .1659045 / 4.27678766 / .1909945 / .36438578
64 / .0025 / 655.1226234 / .1702767 / 4.54171599 / .1330004 / .29487426
64 / .00125 / 655.2442913 / .1693172 / 4.54260312 / .1330990 / .29500221

At N64 fine, omega max on grid 408.73456; full instantaneous I' on zero-padded same field 283008.09, projected I' 104598.30. Padding computes all quadratic output modes of the interpolant, NOT a finer evolving solution. Energy budget relative defect (sample trapezoid) 2.3142e-6 at N64 fine; this is NOT a spatial error bound. Temporal agreement good; spatial convergence emphatically NOT achieved. Fixed physical initial spectrum, same domain. One additional local viscosity control attempted but timed out; no result assigned. No evidence of singularity or regularity can be inferred from these short underresolved runs. Crucial negative result: total energy loss alone does not force prompt decay of G or W=EG.

## Submitted CI campaign
N96 and N128 to .2; N192 to .1; paired N96 dt controls; N96 tenfold viscosity control; Taylor-Green and independent random holdout at G=144. Adaptive CFL cap with fixed output times, raw traces, checkpoints and padded final tangent on N<=128 (memory). Reproduce local fixed-step pilot separately; CI uses adaptive caps, not identical dt history. Jobs may fail/time out under runner limits, and must be read before any conclusion. Native ns_lemma audit of affine energy implications and countermodels; not a PDE theorem or DNS certificate. No main merge, schedule/runtime changes or proof-memory admission. General R3 UNKNOWN.

External hostile candidate: Alpöge–Buckmaster, 20 Nov 2026, https://github.com/tristanbuckmaster/navier-stokes ; public claim and conditional Lean formalization; numerical certificate not available in checked public sources, so cannot reproduce the actual candidate in this experiment. Prior literature: Ayala–Protas arXiv:1605.05742; finite-dimensional maximization of instantaneous enstrophy production. The present input is our own independent stress pilot, not their optimized field.

Require convergence of G, I, P, maximum vorticity, common physical shell tails and discarded tangent before interpreting an apparent turnover. Do not equate time-step convergence with continuum resolution. If numerical failure occurs, label insufficient resolution/budget, not singularity.