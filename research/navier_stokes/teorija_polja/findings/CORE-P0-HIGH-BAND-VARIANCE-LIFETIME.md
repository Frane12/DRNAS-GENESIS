# P0 — high-band lifetime, radial variance suppression, and dynamical scaling obstruction
16 Dec 2026. Analytic continuation of 20a2d2e957a63e3e170fb1e4240473da946f9f4d and 1a8bb4e45ad901c7a3ff2093511b84ccbff47874. Compared prior TURNOVER34 (15e96e5): its total-field Rayleigh quotient identity is not counted as new; here the new work is an R3 centered Fourier estimate on high-band self-production, and a time-resolved scaling obstruction to a uniform energy-cost argument. No claim of bibliographic novelty. Smooth unforced finite-energy R3 prefix, nu>0, unitary Fourier transform, spatial integrals not T3 means. Fix M=2K on each block; w=P_{>=M}u, v=u-w, A=-Delta, E_h=||w||2²/2, Y_h=||grad w||2², X_h=||Aw||2².

## Exact high-band supply and lifetime
F=-<w,(v.grad)v+(v.grad)w+(w.grad)v>. Self-advection is orthogonal to w by incompressibility, pressure orthogonal to w, and all projection pairings are L2. Thus E_h'=F-nu Y_h exactly. If F<=alpha nu Y_h with alpha<1 and Y_h>=y_*>0 throughout [a,b], then (1-alpha)nu y_*(b-a)<=E_h(a)-E_h(b)<=E_h(a). This bounds physical time, NOT dissipative clock exposure.
Define e=2E_h, mu=Y_h/e, V=X_h-Y_h²/e=||(A-mu)w||2², sigma=V/X_h in [0,1]. For nonzero w on R3, V>0, since an L2 Fourier function cannot be supported on a sphere. At w=0 all self production vanishes. G=-2<Aw,Nmix>, Nmix=(v.grad)v+(v.grad)w+(w.grad)v. Then Y_h'=H+G-2nu X_h where H=-2<Aw,(w.grad)w>=-8 int det sym grad w (Betchov). Quotient rule gives
    mu' = [H+G-2mu F-2nu V]/e.
In particular no self-creation of high-band kinetic energy, but positive self-production can increase its average squared frequency. No monotonicity of mu, Y_h, or sigma follows.

## R3 centered Fourier estimate — exact
Claim ||w||infty <= C (Y_h V)^(1/4) for a universal C. Set a=(V/e)^(1/2), units of squared frequency, so a²+mu²=X_h/e. For a<=mu apply weighted Cauchy-Schwarz in Fourier space:
    ||w||infty² <= (2pi)^(-3) (2 e a²) I,
    I = int_R3 [ (|xi|²-mu)²+a² ]^(-1) dxi
      = 2pi int_0^infty sqrt(x)/[(x-mu)²+a²] dx
      <= 2pi² [sqrt(mu)/a+sqrt(2)/sqrt(a)].
Here sqrt(x)<=sqrt(mu)+sqrt(|x-mu|), extend the two nonnegative integrals to the whole real axis, using int_R dz/(z²+a²)=pi/a and int_R |z|^(1/2) dz/(z²+a²)=sqrt(2)pi/sqrt(a). Consequently ||w||infty² <= C' e a sqrt(mu)=C' sqrt(Y_h V). If a>mu, V>X_h/2 and the usual homogeneous Agmon bound gives the same claim: split int|what| at radius R, bound by sqrt(4pi)[sqrt(R Y_h)+sqrt(X_h/R)], optimize R=sqrt(X_h/Y_h). Constants include unitary Fourier factor. Applies to vector fields by Euclidean norm; no Lp boundedness of sharp spherical projection. This is a continuum R3 integral estimate; do not transfer the constant to T3.
Centering the self-work uses <w,(w.grad)w>=0:
    H=-2<(A-mu)w,(w.grad)w>,
    |H|<=2 sqrt(V)||w||infty sqrt(Y_h)
       <= C_H Y_h^(3/4) V^(3/4)
       = C_H Y_h^(3/4) X_h^(3/4) sigma^(3/4).
This yields cubic sigma suppression in the Young remainder, rather than only quadratic suppression from naive Agmon+centering. Units Y_h=L³/T², X_h,V=L/T², H=L³/T³; sigma dimensionless. In previous determinant efficiency notation theta^4<= (C_H/a_S)^4 sigma³ (also theta<=1).

## Signed-clock consequence on existing P0 blocks
Let f=X_h/X, r=H/(2nu X), tau_X=Y/(nu X), positive active set A={H>2nu X}. If active, then necessarily
    sigma > (2nu/C_H)^(4/3) (M/Y_h)^(2/3),
by X>=X_h>=M²Y_h. This threshold can tend to zero; not uniform separation. Maximizing a0 x^(3/4)-2nu x over x>=0 (maximum 27 a0^4/[256(2nu)^3]) gives
    (H-2nu X)_+ <= C_* nu^(-3) Y_h³ f³ sigma³ 1_A,
    C_* = 27 C_H^4/2048.
On J_n (Yn<=Y<=2Yn), with dD=nu Y dt:
    int_J (r-1)_+ dt/tau_X
    = (1/2) int_J (H-2nu X)_+/Y dt
    <= C_* Yn nu^(-4) int_J f³ sigma³ 1_A dD.
Therefore the exact signed-clock necessary divergence from 20a2d2e implies at a hypothetical H1 blowup
    sum_n [Yn/(n+1)] int_Jn f³ sigma³ 1_A dD = infinity.
Finiteness would exclude blowup. In particular uniform sigma³<=C(n+1)/Yn on active final ascents is sufficient, but not established. This is a sufficient spectral-width criterion, not a proof of decay of sigma.

## Dynamic negative control: a short positive episode can cost arbitrarily little energy
The smooth compactly supported solenoidal positive-production test field already constructed in b9bb36635ea303b656114d64f4366e9bcc5d2278 has P(v)>nu X(v)>0 after fixed amplitude increase. Let U(t) be the actual local smooth R3 NS solution from that datum. By continuity, some fixed interval [0,s] has H_full/(2nu X)>1+eta, eta>0, and Y(s)>Y(0). For dimensionless lambda->infty take the exact NS-rescaled solution U_lambda(x,t)=lambda U(lambda x,lambda²t) on [0,s/lambda²], same nu. Then E_lambda=lambda^(-1)E, Y_lambda=lambda Y, X_lambda=lambda³X, full H scales lambda³, tau_X scales lambda^(-2), and Delta E_lambda=lambda^(-1)Delta E. All are actual solutions, not scalar moment fixtures. Use a fixed-in-time cut M_lambda with M_lambda/lambda->0, including the P0 order lambda^(1/3)(1+log lambda)^(2/3) with fixed dimensional reference constants. In scaled variables the low projection tends uniformly to zero in homogeneous H1,H2 since its norms are bounded by m||U||2 and m²||U||2, m=M_lambda/lambda. Sobolev interpolation gives uniform convergence of the cubic strain integral; X and Y stay positive on a sufficiently short interval. Thus for large lambda the high-only ratio r_lambda>1+eta/2 throughout. The clock exposure has a strictly positive lambda-independent lower bound:
    int_0^(s/lambda²) (r_lambda-1)_+ dt/tau_lambda
      >= (eta/2) int_0^s nu X(U)/Y(U) dt > 0.
But physical duration and dissipated energy both tend to zero. This disproves a uniform per-episode inequality exposure<=C(Emax,nu)(Delta E)^beta (any beta>0, fixed energy upper bound Emax>0 and fixed cutoff reference parameters, no initial higher-norm dependence), even on actual local smooth solutions. It does NOT disprove an estimate along one fixed solution using its initial norms and history, does not exhibit a full doubling or blowup, and does not assert these independent episodes can be concatenated. It is not a counterexample to global regularity. It identifies exactly why an energy-only lifetime argument cannot finish P0.

## Scope and next priority
Previous total spectral variance TURNOVER34 already established quotient-rule algebra; the high-band centered Fourier inequality and dynamical negative control are the distinct additions here. No new DNS or NHC/interval certificate, no archive re-read; checked main before write, targeted previous commit and TURNOVER34. New derivations analytic, no numerical validation claimed. Next: use the same trajectory and exact high-band mixed flux to control *renewal* of positive centered self-work (or its negative cancellation) across record cut changes; do not repeat energy-only duration or pointwise scaling arguments. Global R3 OPEN.
