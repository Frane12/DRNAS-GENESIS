# Dynamic energy clock 28 — integrability in dissipated energy

Research-only extension of ORCH14 and ORCH16; unforced incompressible R3, positive viscosity. No change to operators, autonomous memory, existing schedule, or theorem registration.

## Conditional analytic statement

Let E=||u||_2^2/2, Z=||curl u||_2^2/2, D=||grad curl u||_2^2. On the smooth maximal interval E'=-2 nu Z and Z'=P-nu D. The ORCH16 estimate (with dimensional viscosity restored) gives P <= 2 M Z + 6 A D, A=||(lambda_2^+-M)_+||_{3/2}. Suppose measurable nonnegative K(t), Z_*>0, M(t)=K(t)(Z_*+Z(t)), A(t)<=nu/12 almost everywhere. Then Z' <= 2 K Z(Z_*+Z)-nu D/2. With the positive measure dmu=-dE=2 nu Z dt,

    log((Z_*+Z(T))/(Z_*+Z(0))) <= (1/nu) integral_[0,T] K dmu.

If a finite maximal endpoint exists and integral K dmu remains finite up to it, Z is uniformly bounded there. Standard H1 continuation excludes that endpoint. This is a sufficient criterion, not proof that its premises hold for arbitrary data. In particular E0 bounds total mu but not the weighted integral.

A genuinely weaker route than uniform K is to bound the energy mass of its high levels. Fix K0>0 and let B_j={2^j K0<=K<2^(j+1) K0}, j>=0. If mu(B_j)<=C 2^(-(1+alpha)j) with alpha>0 and C finite, then the integral is bounded by K0 E0 + 2 K0 C/(1-2^(-alpha)). Bounds need to cover the full maximal interval and must not assume regularity beyond it. This is a research target; the tail condition and distribution bound are not derived here. The ORCH16 initial-time tests cannot certify the time-dependent premises.

## Scalar obstruction and exact finite test

Even smooth positive scalar functions satisfying the energy identity can blow up in Z while dissipating only finite energy: for 0<=t<1, r=sqrt(1-t), nu=1, Z_*=1, Z=1/r, E=4r, K=1/(4r(1+r)). Then E'=-2Z and Z'=2K Z(1+Z). The weighted energy integral diverges: in dyadic r intervals [2^(-j-1),2^(-j)] the energy loss is 2^(1-j), and the increasing K has left-time lower bound 2^(2j)/(4(2^j+1)), so the product is at least 1/4. Thus energy conservation/dissipation alone does not close the continuation inequality. This is a scalar relaxation, NOT a velocity-field solution or PDE blow-up witness; it does not claim the strain-tail hypothesis.

The finite panel compares K_j=2^j with energy losses 2^(-2j) and 2^(-j), plus scalar dyadic lower bounds. Six prefix lengths each, exact independent rational replay, six tamper controls, five native CORE SAT/UNSAT queries with certificate replay. Infinity claims follow from the analytic series identities, not finite UNSAT. No CDCL fallback or proof-memory promotion. Dedicated PR-only CI; no new scheduled workflow. Actual PDE trajectory measurement and uniform bound, independent analytic review, and orchestrator integration remain open.
