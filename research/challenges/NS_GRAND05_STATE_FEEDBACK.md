# GRAND05 — bounded state-dependent feedback, R3

Parent: GRAND04 #161, research CI 46699987091 passed 3/3 at 4cef789dd1f7d600416df0aa29207d68bf182b4c. The general integration check was still active when this branch was chosen. The entire parent panel is reconstructed, not replaced. The GRAND04 finite combined criterion had zero survivors among 200 rows below the baseline training cap; this does not exclude other functions or data-dependent bounds.

## Dynamic coefficients and full chain rule

Use the parent's bounded spectral shape f=2 Z^2/(E D) and regularized fixed-pair geometry h=C/(C+B U^p). For nonzero smooth R3 data, f,h lie in [0,1] under the parent's premises. Fix constants a,b,c,d,e and let
    alpha(t)=a+c h(t)+d(1-f(t)),
    beta(t)=b+e(1-h(t)),
    Phi=alpha f+beta h.
Equivalently
    Phi=a f+b h+c f h+d f(1-f)+e h(1-h).
Therefore
    alpha'=c h'-d f', beta'=-e h',
    Phi'=alpha f'+beta h'+alpha' f+beta' h
        =(a+c h+d(1-2 f))f'+(b+c f+e(1-2 h))h'.
Both expressions are checked exactly for every row and jet. No time-varying free coefficient or reset is allowed. Uniform oscillation width is bounded by |a|+|b|+|c|+(|d|+|e|)/4, since f h in [0,1] and x(1-x) in [0,1/4]. No fitted function can evade this storage budget by accumulating unbounded time-dependent weights.

If a fixed candidate satisfies the actual continuum trajectory inequality Z'/(1+Z)-Phi' <= kappa Z for all smooth prefixes of a datum, with endpoint-independent finite kappa, integration of E'=-2Z yields
    log((1+Z(T))/(1+Z(0))) <= kappa E(0)/2 + oscillation_width(Phi).
This is a conditional sufficient bound, not a proof of its premise.

## Pressure, dissipation and orientation

At the same two fixed physical points, independently reconstruct the entire velocity gradient A, its symmetric strain S, the curl, and the exact pressure-Poisson source
    -Delta p = trace(A^2) = |S|^2 - |omega|^2/2.
Check integral compatibility int trace(A^2)=0 on each compact shape. The pressure gradient cancels under curl; vorticity time derivatives are the actual PDE initial jets, including transport, stretching and diffusion. We do NOT reconstruct the pressure Hessian or claim to enclose later vorticity directions. Pressure-source diagnostics are not a pressure-dependent feedback derivative; such a term would require the nonlocal pressure evolution and its complete bounds. This distinction avoids substituting a local source for pressure itself.

## Native comparison

Reconstruct the same 92 initial pair jets (32 train, 36 holdout, 24 stress), eight geometry parameters and all 200 fixed GRAND04 rows. Add 464 bounded dynamic rows, spanning coupled f h and curved individual storage terms. Compare baseline, fixed, dynamic uncoupled, dynamic coupled, and combined finite minima on the identical frozen training panel. Keep holdout/stress violations separate. Require exact fixed-row scores and the observed parent holdout/survivor regression; no expected new survivor encoded. Native CORE tests minimizers, strict-better UNSAT, out-of-training counterexamples and all-panel survivors. Archive source hashes, CNFs, independently replayed SAT/UNSAT certificates and exact candidate data. Reject altered coefficients, storage cap, scores, omitted chain-rule contribution and pressure source. Report pressure and chain-rule diagnostics as arithmetic, not proof of actual trajectories.

The held-out panel was already used in GRAND04; this is paired development validation, not a fresh blind assessment of an adaptively designed model. The fixed pairs are not continuum coherence bounds. Compact C3 fields, independent analytic smoothness/continuation review, uniform nonlocal estimates and arbitrary-data coverage remain open. No CDCL fallback, extra schedule, theorem-memory promotion or main merge. ORCH25 autonomous controller unchanged; integration is coordinated after parent and exact-head CI.
