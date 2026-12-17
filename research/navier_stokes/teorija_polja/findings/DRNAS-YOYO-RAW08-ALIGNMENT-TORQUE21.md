# DRNAS YO-YO — full NS alignment torque and signed radial gain 21
17 Dec 2026. Targeted continuation of G-DYNAMICAL-RESIDUAL20 (4aa6a63901367f5baf03243cf117455d74a279b5) and RAW08 direct restart. Same frozen cutoffs Q,K, b=P_{>=Q}u, W and eligible windows. No new DNS or proof admission.

## Exact on smooth R3 prefix
Use real inner product on complex Fourier vectors. U=uhat, N=nhat where n=-P div(b tensor b), fhat=full nonlinear acceleration minus N; U'=-nu r²U+N+fhat, r=|xi|. Let a=|U|, h=|N|, e=U/a, v=N/h, c=(e,v). On a,h>0, differentiating both normalized vectors gives
    c'=(h/a)(1-c²)+(v-ce,fhat)/a+(e-cv,N')/h.
Radial viscosity disappears explicitly, but affects N and its derivative. The first term is NONNEGATIVE: response alone aligns toward its forcing. The second and third terms can have either sign.

From the actual PDE, set w=P_{>=Q}(n+f), with f physical far acceleration. Then b'=nu Delta b+w and
    n'=nu Delta n+T,
    T=2nu P div(sum_j (partial_j b) tensor (partial_j b))
      -P div(w tensor b+b tensor w).
Here P is Leray, div acts on symmetric tensors. The product rule proves this without closure. In the angle equation N' can be replaced by That, since (e-cv,N)=0. Do not drop far forcing from w: scalar far-work o(1) is not a vector torque estimate. T includes pressure via projection and cubic terms; local material pressure work is separate.

For -1<c<1, theta=acos c, the exact angular equation is
    theta'=-(h/a)sin(theta) - (v-ce,fhat)/(a sin(theta)) - (e-cv,That)/(h sin(theta)).
Consequently theta' <= -(h/a)sin(theta)+|fhat_perp_e|/a+|That_perp_v|/h. Integrating over a regular interval gives a necessary torque budget for any positive angular excursion: integral of those two norm ratios >= theta(t)-theta(s)+integral (h/a)sin(theta). This is a necessary, not sufficient, condition for loss of alignment; no sign or upper lifetime bound follows. At a or h=0 use the unnormalized production; at c=+-1 do not divide by sin(theta).

## Exact signed logarithmic gain
On a>0 define p=(U,N)/a², q=h/a and g=(U,fhat)/a². Then
    (log a)'=-nu r²+p+g,
    p'=q²-2p²+(U,That)/a²+(fhat,N)/a²-2pg.
The second identity follows by differentiating numerator and denominator using N'=-nu r² N+That. No division by h needed. For a>0 the mode's effective signed near work in RESERVE19 is W a²[p-nu(r²-K²)]. Its integral with the original exp(-2nu K²(t-s)) kernel, summed over modes, is precisely the old effective source (not a second energy account). The desired limsup C_K<3/16 remains open. Units: p,q,g 1/time; p' 1/time²; That acceleration/time. A bound on c alone is insufficient without q and actual weighted energy. No claim of equivalence to material B_hi.

## Adverse exact T3 initial operator and local-in-time alignment
On normalized (2pi)^3 take u=(3 sin y,0,2 cos x+sin x sin y), nu=1/4, K=1, Q=1/2. Exact invariant full NS class: first component 3 exp(-nu t)sin y, vertical w solves w_t=-3 exp(-nu t)sin y w_x+nu Delta_xy w. Pressure constant, no mean, so n is full nonlinear acceleration and f=0. Simultaneous inversion (x,y)->(-x,-y) preserves vertical w and its acceleration: Fourier coefficients real. At mode (1,1,0) U_z=-1/4, N_z=-3/2; c=1, p=6, U'= -11/8, single Fourier coefficient energy derivative (|U|²/2)'=11/32>0. By continuity both coefficients retain sign for some interval, hence c=1 throughout that interval despite viscosity. This is exact local-in-time existence, not a measured duration. Scaling to integer spatial multiples gives analogous T3 examples at arbitrarily large cutoffs across different initial data, not a fixed-data R3 asymptotic counterexample. Universal spontaneous angular decay is false even within this special class; neither regularity nor integrated renewal contraction is disproved.

## Executed finite algebra check
Local Python Fraction, seed171221, 10000 draws of real six-component U,N,f,T vectors with entries randint(-9,9)/d for d=7,11,13,17, l=randint(1,10)/3. A=U.U, B=N.N, P=U.N; dU=-l U+N+f. Verify exactly
    dU.N+U.T-P*(U.dU/A+N.T/B)
    == B-P²/A+N.f-P*(U.f)/A+U.T-P*(N.T)/B
and B-P²/A>=0. Here T in the finite check represents arbitrary N' (not the PDE torque); both are equivalent in angular component. 10000 draws, no failures or zero vectors. Exact rational arithmetic also gave U,N and energy derivative above. These checks are algebra/initial operator only, not DNS or grid/dt convergence. No new run or artifact audit in this focused analytical request. No native CORE (NOT_RUN), no ledger or schedule modifications. Next: control weighted signed p renewal via T and far coupling on the same path; angular self-alignment term cannot be discarded. R3 OPEN.
