# NS BALANCE-CURVATURE36 — exact turnover boundary and absorption gate

Research-only. Follow-up to merged FLUX33 (#176, merge 290786e4bcd9563b1471213107f91f79742b08b5)
and TURNOVER34 (#177, head 15e96e5f5cde76073a64f82ac5310de55e6f3581).
Do not import unmerged code. No cadence, production registry, NHC,
NEMESIS or autonomous memory change.

## Why equality of stretching and dissipation is not enough

For unforced smooth solenoidal R3 or periodic velocity, write
E=||u||_2^2/2, Z=||omega||_2^2/2, D=||grad omega||_2^2,
P=int omega dot S omega, B=P-nu D. Then Z'=B.
At B=0 the sign of B' matters. The material derivative of strain is
D_t S=-S^2-Omega^2-Hess(p)+nu Delta S, with Omega omega=0.
Using D_t omega=S omega+nu Delta omega and incompressibility gives

    P' = int |S omega|^2 - int omega dot Hess(p) omega
         + 2 nu int Delta(omega) dot S omega
         + nu int omega dot Delta(S) omega.
    B' = P' - 2 nu int grad(omega) : grad(omega_t).

Thus pressure and the evolution of viscous dissipation must be retained.
At a smooth state with B=0 and B'<0 there is a strict local maximum
of Z if the solution is defined on a two-sided neighborhood; at an
initial endpoint it implies decreasing Z immediately afterward.
B'>0 at initial balance instead implies immediate increase.
No claim that B'<0 at all balance states.

For each real solenoidal periodic Fourier polynomial v with P(v)!=0,
the amplitude a=nu D(v)/P(v) (signed if needed) makes B(av)=0 exactly.
Compute both velocity time derivatives using the complete projected
convolution, then compare Z'' with independent material strain and
pressure contributions. No Fourier truncation or time stepping.
Use four three-mode polarization families and four amplitude tuples,
two viscosities. Include zero-production controls (single shear and
same-shell ABC). Exact initial jets only, not a trajectory or R3
counterexample. Native SAT/UNSAT queries select boundary growth/decay
witnesses and reject algebraic failures in the finite catalog. A positive
curvature witness refutes the assertion that equality itself forces
decay in the periodic problem.

## A sufficient irreversible absorption gate on R3

This is a conservative version of the classical small-data mechanism,
not a new universal theorem. Assume positive viscosity, smooth finite
energy H1 data, and the usual continuation theorem. Use ORCH16's
Sobolev/Betchov estimates: P <= (2/sqrt(6)) int |S|^3,
||S||_2^2=Z, ||grad S||_2^2=D/2, and homogeneous Sobolev
||S||_6 <= (4/sqrt(3)) ||grad S||_2.
Interpolation gives P <= 2 (ZD)^(3/4) (the actual constant from
these estimates has fourth power 2048/243 < 16).
Fourier Cauchy-Schwarz yields D >= 2 Z^2/E. At E,Z>0:

    P/(nu D) <= 2^(3/4) (EZ)^(1/4)/nu.

If EZ <= nu^4/128 at some existing smooth time t0, then P<=nu D/2.
A first-exit argument, using nonincrease of both E and Z inside a
slightly larger strict decay region EZ<nu^4/8, makes the gate invariant.
In particular Z' <= -nu D/2 <= -nu Z^2/E(t0), so

    Z(t) <= Z(t0)/(1+nu Z(t0)(t-t0)/E(t0)).

This gives H1 continuation after admission. The zero-field case is
trivial. The unsolved task is proving arbitrary actual R3 trajectories
enter this gate before any finite maximal endpoint, or establishing
a stronger sufficient estimate. No periodic-to-R3 inference.
Compact initial-field data in the exact panel come from the existing
ORCH15 potential with explicit rational amplitude changes, not time
samples. They are H1 initial moment fixtures (not claimed smooth
C-infinity trajectories). Check the fourth-power inequalities without
floating point and compare a safe admission with fixed-energy
concentration. No claim that a failed sufficient gate implies singularity.

All results scoped, independent arithmetic/physical identities and
native certificate replay, no CDCL fallback or proof promotion.
