# P0 — absolute donor-flux moment and internal-cascade obstruction on record ascents
16 Dec 2026. Analytic continuation of 979bbf6636b6ba22d0d3d788d59de1da3c9b697f and 20a2d2e957a63e3e170fb1e4240473da946f9f4d. Reviewed FT32-SPECTRAL-FLUX-MOMENT-PILOT (cfb82d8: sharp full-field moment identity), COMPOSITE54 (cc920c4: donor commutator and local Duhamel windows), and COMPOSITE-BRIDGE09 (5b35a36: scaling obstruction). These identities and earlier donor decomposition are not counted as new; the distinct addition is an absolute all-cut donor moment on the same record ascents, its signed internal-cascade consequence, and an explicit continuous radial scalar transport control. No bibliographic novelty claim. Smooth unforced finite-energy R3 prefix; spatial integrals, unitary Fourier transform, nu>0. E=||u||²/2, Y=||grad u||², X=||Delta u||²; dD=nu Y dt.

## Exact separated upper-band energy flux
Fix M=2K in a record block, v=P_{<M}u and w=P_{>=M}u. Let chi be a smooth even radial cutoff between 0 and 1, nonincreasing in radius, equal to 1 on [0,1] and 0 on [2,infinity). Set Q_R=chi(D/R), T_R=I-Q_R, and m=1-chi. For R>=2M define
    E_R=(1/2)<w,T_R w>, D_R=<grad w,T_R grad w>,
    Pi_R=-<T_R w,(w.grad)w>,
    F_R=-<T_R w,(v.grad)w+(w.grad)v>.
Then E_R'=Pi_R+F_R-nu D_R exactly. The pressure term vanishes only in these divergence-free test pairings; the v-v term has Fourier support below 2M, hence is absent. Pi_R is internal redistribution, not creation of the kinetic energy of w. Do not equate signed production to positive-only flux.

Both w occurrences in F_R may be replaced by z=P_{>=R/2}w, since T_R kills lower modes and multiplication by v or grad v shifts Fourier support by <M<=R/2. For transport, v.grad is skew-adjoint:
    <T_R z,(v.grad)z>=(1/2)<z,[T_R,v.grad]z>.
If k_R is the convolution kernel of Q_R, integration by parts in its kernel formula (div v=0) gives
    ||[T_R,v.grad]z||2 <= ||grad v||infty ||z||2 int |a||grad k_R(a)| da.
The kernel integral is independent of R by dilation. For strain use ||T_R z||2<=||z||2. Thus for all R>=2M simultaneously
    |F_R| <= C_chi ||grad v||infty ||P_{>=R/2}w||2².
This uses sharp projections only as L2 contractions and exact support; no sharp spherical Lp multiplier assumption. By Tonelli and int_0^infty 2R 1_{R/2<=|xi|} dR=4|xi|²,
    int_{2M}^infty 2R |F_R| dR <= 4 C_chi ||grad v||infty Y_h
                                  <= C M^(3/2) sqrt(Y_l) Y_h.
This is an absolute donor-flux moment, retaining all frequency cuts and times, not cancellation of positive and negative donor work. Units L³/T³; F_R and nu D_R have L^5/T³.

## Same-trajectory harmonic summability
Use prior first-record notation Yn=2^n Y0, I_n=[tn,t_(n+1)], J_n final ascent, Yn<=Y<=2Yn there. Fix M_n=2K0(Yn/Y0)^(1/3)(n+1)^(2/3) separately within each block. Let q_n=sup_Jn Y_l/Y. With Delta E_n=nu int_In Y dt and sum Delta E_n<=E(0),
    sum_n 1/(n+1) int_Jn [1/Y] int_{2M_n}^infty 2R |F_R| dR dt
      <= C (2K0)^(3/2)/(nu sqrt(Y0)) sum_n sqrt(q_n) Delta E_n
      <= C (2K0)^(3/2)/(nu sqrt(Y0)) E(0).
Exact for every smooth prefix and all completed records, no monotonicity of Y outside J_n or assumption about pressure. Do not extend the estimate to gaps with Y<Yn. No derivatives of moving cutoffs; at cut changes the high-band storage may drop, which is not an extra viscous loss.

## Signed internal-cascade requirement
For all R>0 define Pi_R and D_R as above even if R<2M (the donor split only has the stated form for R>=2M). Let c_m=int_0^infty 2s m(1/s)ds in [1/4,1], so int_0^infty 2R T_R dR=c_m(-Delta) as quadratic forms. By Fubini, justified by ||Delta w||2 ||(w.grad)w||2<infinity on smooth prefixes,
    (2/c_m) int_0^infty 2R Pi_R dR=H=-2<(-Delta)w,(w.grad)w>=-8 int det sym grad w,
    (2/c_m) int_0^infty 2R nu D_R dR=2nu X_h.
For R<2M, self-energy cancellation yields Pi_R=<Q_R w,(w.grad)w>, hence |Pi_R|<=C R^(3/2) sqrt(Y_h)||w||2². Since ||w||2²<=Y_h/M²,
    int_0^{2M} 2R |Pi_R| dR <= C M^(3/2)Y^(3/2),
    int_0^{2M} 2R nu D_R dR <= 4nu M² Y_h.
Also X_l<=M²Y_l. Define
    Psi_n=(2/c_m) int_{2M_n}^infty 2R(Pi_R-nu D_R)dR,
    C_n=int_Jn Psi_n/Y dt.
Then |Psi_n-(H-2nu X)|<=C[M_n^(3/2)Y^(3/2)+nu M_n²Y].
Use prior B_n=int_Jn(H-2nu X)/Y dt:
    |C_n-B_n| <= C [M_n^(3/2)/(nu sqrt(Yn))+M_n²/Yn] Delta E_n.
The first coefficient is proportional to n+1 and the second decays as 2^(-n/3)(n+1)^(4/3). Thus sum |C_n-B_n|/(n+1)<infinity. Combining with 20a2d2e,
    sum_n |C_n-log 2|/(n+1)<infinity
at a hypothetical H1 blowup. In particular for every delta>0 the indices with C_n<log 2-delta have finite harmonic weight. This is a genuine necessary internal-cascade condition: the upper-cut *signed* flux moment must beat its viscous loss by order one on harmonically almost all record ascents, while direct low-band donor flux in the same moment is absolutely summable in harmonic weight. Finiteness of sum (C_n)_+/(n+1) would exclude blowup; not proved. This does not establish that all individual cuts have positive flux, that high-band kinetic energy grows, or that energy transfer during gaps is small.

## Explicit scalar adverse control (NOT a velocity or an NS solution)
A scale-moving broad nonnegative radial spectral density can satisfy energy balance, signed cut balances, centered self-production bound, and forward flux, without any direct low donor. This is a stronger accounting control than an unspecified concatenation of independent scaled solutions. Fix a physical wavenumber kappa>0 and squared L2 amplitude e0>0. Let p(s)=6(s-1)(2-s) for s in [1,2], zero otherwise; integral p=1. m2=int s²p=23/10, m4=int s^4 p=201/35, m4-m2²=317/700>0. These numbers and the flux moment polynomial were checked with exact symbolic integration locally. Set lambda(0)=1 and lambda'=2nu kappa² m2 lambda³, i.e. lambda=(1-4nu kappa² m2 t)^(-1/2), T=1/(4nu kappa² m2). Model squared L2 mass e0/lambda distributed at radii kappa lambda s:
    E=e0/(2lambda), Y=e0 kappa² m2 lambda, X=e0 kappa^4 m4 lambda³,
    V=e0 kappa^4(m4-m2²)lambda³, sigma=317/4020.
Then E'=-nu Y exactly, Y tends to infinity at finite T, and total dissipated energy is E(0). For sharp tail radius R, z=R/(kappa lambda), E_R=e0/(2lambda) int_z^infty p, D_R=e0 kappa² lambda int_z^infty s²p. Define purely internal signed flux by the scalar balance Pi_R=E_R'+nu D_R:
    Pi_R=nu e0 kappa² lambda [int_z^infty (s²-m2)p(s) ds + m2 z p(z)] >=0.
The centered upper-tail integral is nonnegative because s² is increasing and its full centered mean zero; the boundary term is nonnegative. It is zero below and above the support. Exact symbolic check: on [1,2] bracket=3(z-2)(z-1)(4z³-3z²-65z+18)/10; its int_1^2 2z times bracket =7723/700=m2²+m4. Thus the cut moment gives H=Y'+2nu X=2nu e0 kappa^4(m2²+m4)lambda³. Smooth monotone tail multipliers are positive mixtures of sharp tails, so their scalar balances also hold. By choosing e0 sufficiently large (threshold proportional to nu²/kappa, with fixed p and C_H), H<=C_H Y^(3/4)V^(3/4) of 979bbf6 holds as an algebraic inequality for all t. This checks compatibility, not realization of H as a cubic strain integral. The model has no direct low donor once M_n below the support; on late record blocks lambda_n=2^n, M_n/(kappa lambda_n)->0. Delta E_n=e0/(4*2^n) is summable, B_n=log 2, and the internal-cascade signed condition holds up to the already bounded truncation error (in fact net flux below support zero and low-cut viscous moment truncation small). There is no contradiction in the scalar ledger. It does NOT supply Fourier phases, solenoidal triad amplitudes, pressure dynamics, a genuine flow trajectory or a counterexample to regularity. It shows why zero low donor plus forward transfer, shrinking energy and the current centered moment bound alone cannot prove regularity.

## Scope / next single priority
New result is exact absolute donor moment and its record-harmonic decoupling, plus an explicit continuous scalar adverse control; prior sharp moment and commutator are cited above and not claimed new. No new DNS, artifact reread, interval/native certificate, or exhaustive run check; current main and prior related commits verified. Next: use actual Fourier triad phase/incompressibility constraints (or signed strain evolution with pressure) to bound internal signed flux moment; do not repeat energy-only renewal accounting or treat the scalar model as NS. Global R3 OPEN.
