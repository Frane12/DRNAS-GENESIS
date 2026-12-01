# GRAND11 — energy clock and turnover search

Parent: GRAND10 #167, exact head e9b9ada9accea4484569681b74c2a7ca7dd382db; CI worker 46718332167 classified 112/112 initial pressure contractions and all 44 initially growing enstrophy jets.

## Conditional whole-space result

Use E = (1/2) integral |u|^2, Z = (1/2) integral |omega|^2, D = integral |grad omega|^2 and P = integral omega dot S omega. With no force and sufficient smoothness/decay, E' = -2 nu Z and Z' = P - nu D. For E0>0 and Z0>0, suppose a smooth finite-energy solution exists on [0,T*], where T*=E0/(2 nu Z0). If Z is nondecreasing there, integration yields E(T*) <= 0. Nonnegative energy forces u(T*)=0, inconsistent with Z(T*)>=Z0>0. Hence there exists an earlier time with negative Z'; with positive initial Z', continuity gives a transition through zero. Existence through T* is a premise, not a consequence. The energy clock cannot rule out singularity before T*, nor bound arbitrary transient growth.

Replay this algebra on all 112 frozen GRAND10 initial jets, preserve the 44 initial-growth cases, and audit exact finite SAT/UNSAT queries and altered horizons. No inference from finite SAT to general smooth existence.

## Numerical experiment, explicitly not a whole-space time certificate

For selected profiles 0,1,4,5 choose the least concentrated actual frozen growing case when available. Put y=q^2 x, tau=A q^5 t, v=u/(A q^3), A=10000, so the normalized viscosity is 1/(A q). Preserve the initial compact curl field, including its sign. Recompute the exact GRAND10 Newton pressure interval from the source correlation and all kernel orders. Compare initial periodic pressure, energy, enstrophy, production and viscosity with the exact whole-space initial results.

Evolve the unforced rotational Navier–Stokes nonlinearity using Fourier Leray projection, strict 2/3 dealiasing, adaptive CFL-limited RK4, and record E, Z, P, mu D, net production, spectral tail and divergence. Repeat on (N,L,H)=(48,4,128),(48,4,256),(64,4,256),(96,6,256), where H is the reciprocal maximum time step. Expanded L=6 retains the fine L/N spacing. All runs reach scaled tau=2 if stable; report a sampled positive-to-negative bracket and every refinement disagreement, not a certified root. The periodic copies differ from R3, especially for nonlocal pressure. A sampled crossing is accepted as a refined numerical observation only if all four runs pass initial, pressure, balance, tail and paired comparison thresholds, with nearby brackets. Failure is UNKNOWN, not singularity. Native SAT/UNSAT checks finite reported candidate classifications; no certificate of continuous trajectory or of arbitrary-data regularity. Existing NHC acceptance and scheduling cadence are unchanged.
