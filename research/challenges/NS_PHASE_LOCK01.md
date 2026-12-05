# NS PHASE-LOCK01 — whole-lifecycle mechanical feeding

Research-only campaign, continuation of CYLINDER-BRIDGE02 (run 47299417548, commit 3acdf20cf9d02e2ee70ed2414b8416c715b7f9cd). Not a native certificate or an arbitrary-data regularity theorem. Do not merge or admit to CORE without independent review.

## Exact obligation (R3, unforced, viscosity normalized to 1)

Use backward similarity variables tau=T-t, s=-log(tau), y=(x-a)/sqrt(tau), U=sqrt(tau)u, P=tau p. Smoothness is assumed before a possible first singular time. Set B=P+|U|^2/2, L=Delta+y.grad/2+1/2, W1=erf(r/2)/r, W2=1/(2+r^2), W=W1+W2. The smooth radial limits are used at r=0.

L W1=0 and L W2=-W2[1/4+(r^2-6)^2/(4(r^2+2)^2)] <= -W2/4.

For suitable smooth fields and integrable weighted quantities, spatial cutoff/integration by parts gives H'+J+H2/4 <= F, with H=(1/2)int W|U|^2, H2=(1/2)int W2|U|^2, J=int W|grad U|^2 and F=int W'(B-Bbar) U_r. Bbar is the spherical average. Its subtraction follows from zero flux of U through each sphere. Define R=int W2 U_r^2, gamma=R/(2H2), A=int (W')^2/W2 (B-Bbar)^2, chi=F_+/sqrt(R A). Set a zero-denominator ratio to zero when its numerator is zero. Assuming the quantities are finite, Cauchy-Schwarz gives 0<=gamma,chi<=1. Young's inequality yields F<=H2/4+2 gamma chi^2 A and H'+J<=2 gamma chi^2 A. Neither an unforced pressure nor finite total kinetic energy alone gives a proved uniform time-integrability bound for the right side.

If the phase budget int_{s0}^infinity gamma chi^2 A ds is finite, then int J ds is finite. For viscosity 1 and r sufficiently small, the physical backward cylinder ending at (a,T) satisfies

D(r)=(1/r)int_{T-r^2}^T int_{B_r(a)} |grad u|^2 dx dt
 <= (1/erf(1/2)) int_{-log(r^2)}^infinity J(s) ds -> 0.

This is a sufficient local epsilon-regularity route, subject to the suitable-solution and integrability hypotheses. It is not a proof of the budget bound or uniform continuation for arbitrary initial data on R3. No new physical force is introduced by either weight.

## PHASE-LOCK01A: exact initial-state obstruction

The compact solenoidal profile on |x|<1 is V=f(q)M x+g(q)(x.M x)x, q=|x|^2, M=diag(-1/2,-1/2,1), b=(1-q)^k, f=b+2q b'/3, g=-2b'/3. Outside the unit ball V=0. V is C^(k-2), H^(k-1) for k=6,7,8; it is not literally C-infinity. The radial speed is b r P2(cos theta). Smooth solenoidal compact approximants follow by convolution and preserve a strict flux sign by continuity in sufficiently high Sobolev norms.

Only the degree-2 Legendre component of B contributes to the weighted flux. Solve that mode of -Delta p=tr((grad V)^2) using the regular-origin and decaying-exterior Green formula. Verify the mode equation and matching at r=1 exactly. The kinetic contribution is projected onto the same mode. Integrate with rational alternating-series enclosures for W1' and W2', including tails and rational pi bounds. This is an exact sign test on admissible initial states, not a time-evolved solution. V -> -V flips the cubic flux but leaves quadratic dissipative losses invariant. Multiplication by a sufficiently large amplitude can overcome the initial weighted losses. This rejects a universal instantaneous stabilization inequality, not a cumulative one. The amplitude thresholds are sufficient upper bounds, not optimal physical thresholds.

## PHASE-LOCK01B: independent exploratory dynamics

Run projected, dealiased, rotational-form periodic Fourier simulations for amplitudes -300,-100,100,300; viscosity 1; t in [0,0.01]; similarity reference T=1. Compare N=32 and N=48 on [-2,2]^3 and N=72 on [-3,3]^3 (matched dx with N=48). The initial k=6 compact shape is periodized and spectrally projected. Time stepping is Strang splitting with exact heat substeps and SSPRK3 projected advection. No forcing. Measure energy, relative divergence, discrete pressure Poisson residual, F, gamma, chi, A and J at nine output times. Report signed flux, nonnegative phase-budget integral, spatial and matched-dx box differences, and energy drift. The sphere diagnostics use full interior balls and finite radial bins; spherical averages, quadratures, time integration and discretization are approximate. Boundary fluxes of truncated weighted quantities are not certified. A change of sign, apparent decay or coherence is an empirical observation only. The three grids are not independent PDE trajectories in the statistical sense and no 95% CI is claimed.

All B-stage data are T3_FINITE_BOX_EMPIRICAL_ONLY, not R3 certificates. A green run means the specified computations completed, not that phase decay or global regularity was established.

## Next obligations / gates

- PHASE-LOCK02: independent analytic review of the W identities, cutoff removal, pressure mode, rational tails and all hypotheses in the epsilon-regularity transfer; reproduce at exact commit.
- PHASE-LOCK03: challenge the phase-integrability conjecture with adversarial and multi-vortex configurations; refine time step, spatial scale, box and diagnostics; require paired convergence before interpreting numerical trends.
- PHASE-LOCK04: derive a whole-space continuum residual bound for evolving compact initial data, with nonzero initial error and non-resetting terminal handoffs (compatible with the existing continuous bridge only after review). Track error in pressure, radial flux and weighted norms, not just point samples.
- PHASE-LOCK05: seek a scale-critical analytic bound for the cumulative phase budget or an equivalent signed feeding deficit. Explicitly test delayed tails, long coherence, and nonperiodic or twisted recurrence. A finite prefix cannot establish integrability at infinity.
- NEMESIS: attack every universal claim by scaling, pressure nonlocality and adversarial initial configurations. NON-HALLUCINATION: independently replay certificates, retain exact source and report UNSUPPORTED/UNKNOWN rather than extrapolate.
- No changes to main, solver, registry, orchestrator or existing workflows. No merges. Universal regularity remains UNKNOWN.
