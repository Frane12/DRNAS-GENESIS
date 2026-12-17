# DRNAS YO-YO — low-acceleration double-memory commutator decay 25
17 December 2026. Targeted continuation of DOUBLE-MEMORY-COMMUTATOR24 (71a23aa722ceabdbd7d8fb7d58077bc5aa43b98b), with its exact frozen W, Q, K, M_d, B*, eligible intervals and no change to threshold. This controls the low-ACCELERATION channel of BOTH quartic commutators, not all low external velocity legs. No bibliographic novelty claim.

## 1. Exact symbol bounds, R3
Smooth real solenoidal finite-energy unforced NS prefix [0,T), nu>0, unitary Fourier transform with radian wavevector and sufficient regularity. Put x=r/K, delta=nu K² d >=0 and m(x)=nu K² M_d(Kx). The symbol from 24 is zero for x<=1; for 1<x<2 it is e^(-2delta)(1-e^(-2delta(x²-1)))/6; for x>=2 it is e^(-2delta)(1-e^(-2delta(x²-1)))/(2(x²-1)). Continuous at the two joins. Thus 0<=m<=1/6. In the transition x m'= (2delta/3)x² exp(-2delta x²)<=1/(3e). On x>=2, with y=x²-1 and z=2delta y, x m'=exp(-2delta) x²/y² [(1+z)e^(-z)-1]. Since 0<=(1+z)e^(-z)<=1, |x m'|<=x²/(x²-1)²<=4/9 (also <=16/(9 x²)). Hence a.e. |r M'_d(r)|<=4/(9nu K²), uniformly in lag. For any p,q with |q|<=ell<=K/4, integrate along p+theta q: on the active derivative support |p+theta q|>=K and |p|/|p+theta q|<=1+ell/K. Therefore
  |p| |M_d(p+q)-M_d(p)| <= (5/9) |q|/(nu K²).
If the difference is nonzero both endpoint radii exceed or equal K-ell>=K/2. Piecewise Lipschitz symbol, no derivative of a sharp projector needed.

## 2. Exact split and uniform fixed-data vanishing low acceleration, R3
Let b=P_{>=Q}u, w=P_{>=Q}N_full(u), N_full=-Leray div(u tensor u). C4(M;w)=<w,[b.grad,M]b>+1/2<b,[w.grad,M]b> from 24; linear in w at fixed b. Split w=w_l+w_h at ell<=K/4, w_l=P_{<=ell}w. Define L_l=(2pi)^(-3/2) integral |q||what_l(q)|dq, B=||P_{>=K/2}u||²/2. Since M w_l=0, skew adjointness gives
  <w_l,[b.grad,M]b>=-<M b,(b.grad)w_l>.
Only b modes >=K-ell enter the RHS. Young/Cauchy with M norm <=1/(6nu K²) bounds it by 2B L_l/(6nu K²). For the second commutator use the symbol difference of section 1 and two parent-tail factors in convolution: |1/2<b,[w_l.grad,M]b>|<= (5/9) B L_l/(nu K²). In combination,
  |C4(M;w_l)| <= (8/9) B L_l/(nu K²).
This controls both appearances of the same low acceleration; not a new loss term. In R3 |N_fullhat(q)| <= |q| (2pi)^(-3/2) ||u||2² by the Frobenius tensor norm and Leray contraction, including pressure projection. Integrate |q|² over the ball to get L_l <= E ell^5/(5pi²), E=||u||²/2. The ordinary energy identity gives E<=E0. For every original window I of length <=1/(nu K²), and B*=sup B>0,
  |integral_I C4(M_(t-v);w_l(v))dv|/B* <= 8 E0 ell^5/(45 pi² nu² K^4).
If B*=0 take normalized contribution zero. Choose ell=2Q=2 K0^(1/3)K^(2/3) for fixed K0>0 and K>=512 K0 so ell<=K/4. The RHS is
  (256/(45pi²)) (E0/nu²) K0^(5/3) K^(-2/3) ->0.
The estimate is uniform over all such windows, without requiring uniform critical tail size, monotonic shell energies, or a time integral of higher derivatives. It applies also to the signed eligible RAW08 windows. Units: L_l time^-2; M time; C4 energy/time; normalized RHS dimensionless. For the other low-velocity legs and high acceleration w_h there is no such estimate established here. Initial endpoint and cubic viscous terms from 24 remain; cannot infer C_K<3/16 or B_hi from this bound alone. No material pressure equivalence asserted.

## 3. Executed independent finite tests (not DNS)
Local NumPy script, seed171225, 200000 logarithmically sampled x=exp(uniform(-2,6)) and delta=exp(uniform(-12,5)) tested the explicit dimensionless symbol and its derivative: max m=.07830193658006707, max |x m'|=.1364797157910866, no violations of the analytic bounds. Sampling is not a proof of the sup constants.
Separate normalized T3 static Galerkin checks: N=24, real Gaussian initial fields projected to zero-mean solenoidal modes max_i |k_i|<=7, 8 fields, (K,Q,ell)=(5,.5,1.25),(6,1,1.5),(7,1,1.75), nu=.02,.2, d=.4/(nu K²). Products on full grid then retained mask (no alias into retained support). w is full nonlinear acceleration with >=Q projection, not n alone. Compared C4(w_l) with -<Mb,(b.grad)w_l+(w_l.grad)b>, and C4(w)-C4(w_l)-C4(w_h). 48 correlated cases, max absolute residual 4.675621868843738e-18; max |C4(w_l)| / [(8/9) B L_l/(nu K²)]=.0006657583366236634, zero violations. 4 positive and 44 negative values. L_l here is discrete sum, not the R3 ball bound. No claim of sign or full continuum convergence.
Reproduction (NumPy; normalized Fourier FFT norm='forward', inverse real; adv(a,b)=FFT(sum_j a_j partial_j b) masked, proj=solenoidal projection and mask):
    rng=np.random.default_rng(171225)
    x=np.exp(rng.uniform(-2,6,200000)); delta=np.exp(rng.uniform(-12,5,len(x)))
    # evaluate formulas of section 1, then continue same RNG state
    for i in range(8):
      u=proj(fft(rng.normal(size=(3,24,24,24))))
      for K,Q,ell in [(5,.5,1.25),(6,1,1.5),(7,1,1.75)]:
        b=u*(r>=Q); w=-proj(adv(u,u))*(r>=Q); wl=w*(r<=ell); wh=w-wl
        B=norm2(u*(r>=K/2))/2; L_l=sum(r*sqrt(sum_components(abs(wl)**2)))
        for nu in [.02,.2]:
          # construct M from section 1 with delta=.4
          C=lambda v: inner(v,adv(b,M*b)-M*adv(b,b))+.5*inner(b,adv(v,M*b)-M*adv(v,b))
          # compare C(wl), -inner(M*b,adv(b,wl)+adv(wl,b)), split and bound
This is a recipe, not an uploaded standalone script. No time evolution or dt tests.

## Operations and next
Verified HEAD 71a23aa7 and previous complete finding; latest five Actions runs (49960039050 skipped,49959347987 failure,49953385565/49953378033/49953348826 success) and latest five artifacts (17072824842/17072604286/17072559249/17071405764/17071150446) unchanged. No repeated archive downloads, no independent exhaustive ledger or historical audit. No DNS/native CORE dispatch (NOT_RUN), no schedule, threshold, proof ledger or index edits. Next: isolate high acceleration w_h in the same signed double memory and exploit full transport cancellation, or test the remaining contribution on existing complete late-record fields. R3 OPEN.
