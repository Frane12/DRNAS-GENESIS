# NS R3 PRESSURE-BAND-LOCAL01 — near high-speed pressure-source localization of signed recharge

Inactive analytic proof adapter for LOCK24 #259, exact source 6bf31ef9cfba7cc3dd0e8ed3438a10be36149aee, dedicated run 47508866280 and common run 47508866165 successful. LOCK25/26 #260/261 are separate successors; not duplicated. Source #259 has pending independent continuum review; native CORE admission of this new route NOT_RUN. Scope: full velocity of unforced incompressible NS on R3 with positive viscosity, smooth finite-energy H^s prefix [t0,T), sufficiently regular for the energy and truncated velocity identities, normalized pressure. No T3 transfer or claim of novelty or global regularity. This is pre-admission analytic work, not a new experiment or scheduled worker.

## 1. Exact band pressure work

Write m=|u|, n=u/m on m>0, g=n·grad m, G=||grad u||_2^2, E0=||u(t0)||_2^2/2>0. Energy gives int_(t0)^T G dt<=E0/nu. Zero datum is trivial. Use the fixed-level identity from LOCK24, P_lambda=lambda int_(m>lambda) p g/m dx. For each L>0 set B_L(m)=0 for m<=L and B_L(m)=(min(m,2L)^2-L^2)/(2m) for m>L. On smooth slices, finite-band Fubini gives

    Bwork_L(t)=int_L^(2L) P_lambda(t) d lambda = int B_L(m) p g dx.

The exact weight satisfies 0<=B_L(m)<=min(3m/8,3L/4) 1_(m>L); both bounds sharp at m=2L. This is a signed pressure contribution. The same linear identity defines the band work for any pressure component, not an assertion that the components are separate pressures of solutions. Full band work is time-integrable for each fixed L by LOCK24's clipped-vector estimate. No exchange of an infinite signed level integral with time is needed.

## 2. Split the full pressure by source speed and distance

Let U*=nu^3/E0 (speed), ell*=E0/nu^2 (length), z=L/U*>=1. Choose fixed (for each band) mu=U* z^(1/4), R=ell* z^(-2/9). For any time define u tensor u = F_lo+F_hi by source speed |u(y)|<=mu versus >mu, and p_lo=R_i R_j(F_lo,ij), p_hi=R_i R_j(F_hi,ij), summing i,j. Let K_ij be the classical second derivatives of the Newton kernel away from zero. Choose any fixed smooth radial cutoff 0<=chi<=1, chi=1 for distance/R<=1 and chi=0 for distance/R>=2. Define
    p_far(x)=sum_ij int K_ij(x-y)(1-chi(|x-y|/R)) F_hi,ij(y) dy,
    p_near=p_hi-p_far.
This retains every pressure contribution including the singular integral's contact term in p_near. The near source is restricted to |u(y)|>mu and |x-y|<=2R. It need not lie on a particular vortex, and the target set {m>L} need not be connected. No pressure output truncation, motion of a spatial center, time derivative of an indicator, or moving-filter term is used. This is the full u balance, not an autonomous equation assigned to LOCK13's residual v.

The far bound is ||p_far||_infinity<=C E0/R^3 by the separated Newton kernel. For low source, standard Calderon-Zygmund L^9 boundedness and energy give
    ||p_lo||_9 <= C ||F_lo||_9 <= C mu^(16/9) E0^(1/9).
All C are finite universal constants (for fixed exponents and cutoff), not fitted or optimized. For A={m>L}, |A|<=2E0/L^2, ||u||_6<=C sqrt(G), |g|<=|grad u|. Thus
    ||m 1_A||_(18/7) <= C sqrt(G) (E0/L^2)^(2/9),
    ||m 1_A||_2 <= C sqrt(G) (E0/L^2)^(1/3).
Holder with exponents (9,18/7,2) and (infinity,2,2) gives the two bounds
    |Bwork_L[p_lo]| <= C E0^(1/3) mu^(16/9) L^(-4/9) G,
    |Bwork_L[p_far]| <= C E0^(4/3) R^(-3) L^(-2/3) G.
At the prescribed choices these coefficients (apart from C) are both EXACTLY nu^4/E0. Therefore on ANY smooth prefix and any interval I within it,
    |int_I (Bwork_L[p]-Bwork_L[p_near]) dt|
       <= C (nu^4/E0) int_I G dt.
The same upper bound holds for the sum of absolute time integrals of the two removed scalar works. These estimates also ensure their improper time integrability on a finite maximal prefix. No unknown future norm is used to choose mu or R. Dividing by nu^3 gives the dimensionless remainder C nu/E0 * int_I G.

More generally, any fixed p>3 gives the exponent (2-2/p) beta-2/3+2/p for a low-speed cutoff mu=U* z^beta by using Holder (p,2p/(p-2),2). Consequently every fixed 0<=beta<1/3 can be used if p is chosen sufficiently large; at beta=(p-3)/(3(p-1)) the z power vanishes. For far radius R=ell* z^-alpha the exponent is 3alpha-2/3, so any 0<=alpha<=2/9 works. These are sufficient ranges from this estimate, not proven optimal. If an exponent is positive, mere finiteness of energy and the vanishing remaining dissipation do NOT ensure that the growing factor times the remaining dissipation vanishes: a scalar tail can decrease more slowly. This is a limitation of the estimate, not a PDE counterexample.

## 3. Necessary recharge must be near high-speed sources (conditional on LOCK24)

For a hypothetical finite maximal smooth time T, LOCK24 derives, using the local Koch–Tataru continuation theorem and its LOCK23 high-speed dissipation premise, that for all sufficiently high L, with t_L the first time ||u||_infinity reaches L,
    int_(t_L)^T Bwork_L[p] dt >= c1 nu^3 log 2,
where c1>0 is a universal constant, not assigned a numerical value. At t<t_L all B_L vanish; t_L -> T by boundedness on compact smooth prefixes. The previous section, using only the ordinary energy inequality and absolute continuity of int G, now yields
    liminf_(L->infinity) nu^(-3) int_(t_L)^T Bwork_L[p_near] dt >= c1 log 2.
In particular eventual smallness of this **signed near-high source band work** along even one unbounded sequence of L is sufficient for continuation (more precisely, a liminf strictly less than c1 log 2 contradicts the necessary condition). This localizes the missing pressure-recharge estimate to progressively faster sources within a shrinking physical distance of faster targets, without assuming one center or one core. All remaining near contributions, including pressure contact terms, must still be estimated. The bound is conditional on the cited continuous LOCK23/24 derivation, whose independent audit is pending. No new proof of that premise is claimed.

## 4. Falsification scope and the external challenge

Under the Navier–Stokes critical scaling at fixed viscosity, U*, L and mu scale like speed, ell* and R like length, z is invariant, and the normalized work is invariant. A kinematic critical core with m~L, radius ~nu/L, and duration ~nu/L^2 has source speed >>mu and separation <<R as z increases. It can therefore lie entirely in the remaining near-high region. Dimensional pressure ~L^2 and grad m~L^2/nu permit O(nu^3) band work; this is only scaling, not an actual trajectory or assumed pressure sign. The result does not contradict a self-similar blowup profile if one exists. External repository tristanbuckmaster/navier-stokes revision ad53419de079eb8f95f60313473374624a348546 (2026-11-20) was checked on 2026-12-05; lean/NOTICE explicitly states that a certificate is not supplied. Conditional formal reduction is not an existence proof. No profile/certificate reproduced, status CLAIMED/PENDING; forced or fractional examples are not used to infer classical f=0 breakdown.

## 5. Reproducibility and gate status

Local execution of exact BigInt audit of band weights, sharp values, exponent boundaries, normalization identities and adverse exponent controls: {"band_fixtures":8384,"sharp_weight_fixtures":64,"source_exponent_fixtures":250,"far_exponent_admissible":21,"normalization_fixtures":1024,"negative_exponent_controls":320,"scope":"exact arithmetic only; no PDE trajectory or theorem checker","native_CORE":"NOT_RUN","analytic_review":"PENDING","universal_regularity":"UNKNOWN"}. The separate Fraction replay is supplied for CI. Both are finite arithmetic checks, not pressure Poisson solves, actual NS trajectories, independent analytic proof audits or native SAT certificates. No new native experiment, route activation, scheduler, main, certificate or ledger changes. Existing reviewed source integration and native CORE/NHC gate must precede an active worker. The new open proof obligation is a uniform bound/depletion of the remaining signed near-high band recharge for the SAME actual R3 solution, from full momentum. Universal regularity UNKNOWN.
