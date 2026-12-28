# Scale-free logarithmic contradiction: explicit necessary coefficient and physical high-speed complement
28 Dec 2026. **PROVED explicit necessary lower coefficient on the original R³ NS singular branch; proved scale-free low-speed pressure donor reduction; upper bound OPEN.** Independent CORE check. No fixed p, no assumed fast scales, no positive energy floor. No new D3 withdrawal, 3/4 D3 untouched.

## 1. Explicit coefficient (not a claimed optimal fluid constant)
Retain exactly the e627042 selective entropy and signed ledger:
  U=||u||2², Z=||grad u||2², A=||Lu||2², L=-Delta, M=max Z, X=M/Z0,
  w=(1+log X)^(-1), h=h0 X^(1/4), e=(|u|-h)_+,
  S_h=int e³/3, q_h=e² u/|u|, J_h=int e²,
  Q(t)=int_0^t w D_h dt, ell(t)=log(1+log X(t)),
  dB_mem=(w²S_h+wh J_h/4)dlogM,
  Rsharp=int_0^t w P_h dt-B_mem=[w S_h]_0^t+Q(t).
Here D_h is the actual nonnegative velocity-entropy Hessian contraction, not a second use of the original D3. The lower estimate is a necessary statement and does not allocate any D_h as an absorption in another proof.

By [Talenti's sharp scalar Sobolev inequality](https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf) on R³, ||f||6≤C_S||grad f||2, C_S²=(4/pi²)^(2/3)/3. For the tensor grad u use scalar Kato on its Euclidean norm and ||grad²u||2=||Lu||2; interpolation gives
  ||grad u||_(18/7)≤C_S^(1/3) Z^(1/3) A^(1/6).
In the exact physical unforced NS enstrophy equation (Leray test Lu removes pressure), clip the first velocity donor at h. With x=||e||9 and r=A/Z:
  Z'/Z≤2h sqrt r + 2 C_S^(1/3) x r^(2/3)−2nu r.
For each fixed 0<delta<1, split this SAME enstrophy viscosity into 2delta nu r plus 2(1−delta)nu r. Optimize each scalar term over r≥0:
  max (2h sqrt r−2delta nu r)=h²/(2delta nu),
  max (2 C_S^(1/3) x r^(2/3)−2(1−delta)nu r)
      =8 C_S x³/[27(1−delta)²nu²].
For g=e^(3/2), the radial part D_h≥2nu int e|grad |u||² gives
  x³=||g||6²≤9 C_S² D_h/(8nu).
So
  Z'/Z≤h²/(2delta nu)+C_S³ D_h/[3(1−delta)²nu³].
Only at active records dlogM=dlogZ; there h²=h0² sqrt(Z/Z0), integrable by the actual energy U'=-2nu Z:
  ell(t)≤h0² sqrt(T U0/(2nu Z0))/(2delta nu)
                  +C_S³ Q(t)/[3(1−delta)²nu³].
These inequalities are valid on every smooth prefix (for Z=0 the zero finite-energy field is trivial). All other times contribute zero to dlogM. The lower threshold for Q is independent of future upper bounds, of number of records, and of U_*. On a hypothetical finite maximal smooth time, the H1 continuation criterion implies M→infinity. First let t→T* with fixed delta, then let delta→0. This order matters. Thus
  liminf_(t→T*) Q(t)/ell(t) ≥ 3nu³/C_S³
                            = (3^(5/2) pi²/4) nu³,
  liminf_(t→T*) Rsharp(t)/ell(t) ≥ (3^(5/2) pi²/4) nu³
                            ≈38.463 nu³.
The second follows from w S_h≥0 and fixed initial storage. The scalar Young optimizations and scalar Sobolev constant are sharp individually, but simultaneous equality for a solenoidal evolving field is NOT established. No claim this is the optimal dynamical constant. A sufficient contradiction target is actually any liminf Rsharp/ell strictly below this constant along times with ell→infinity. The requested little-o upper gives that. Neither uniform-in-time convergence nor a uniform bound of Rsharp is necessary.

## 2. A genuinely scale-free physical donor split, without a new reserve
Let a possibly time-dependent H>0 be a physical speed, not a frequency. Put u_l=min(|u|,H) u/|u|, u_H=(|u|-H)_+u/|u|. Use the true tensor decomposition
  p_l=Riesz_ij[(u_l tensor u_l+u_l tensor u_H+u_H tensor u_l)_ij],
  p_HH=Riesz_ij[(u_H tensor u_H)_ij].
These are true scalar pressure parts, with p=p_l+p_HH. The clipped fields need not be solenoidal; no filtered momentum equation is invented. In particular P_h=P_l+P_HH, with P_l=-<grad p_l,q_h>, each kept signed. By Calderón-Zygmund on L³, ||p_l||3≤C H||u||3. The exact test divergence where e>0 is
  div q_h=e(1+h/|u|) (u/|u|).grad |u|.
Consequently
  ||div q_h||_(3/2)≤2||e||3^(1/2)(int e|grad |u||²)^(1/2)
  |P_l|≤C nu^(-1/2) H U^(3/8) Z^(3/8) sqrt D_h.
Choose H=H0 (Z/Z0)^(1/8), with a fixed dimensional reference H0. Then
  int_0^t w |P_l| ≤ C_data sqrt(int_0^t Z) sqrt Q(t) ≤ C_data sqrt Q(t).
This is a relative estimate using exact existing Q, NOT another allocation of D_h; no absorption of it is asserted. Indeed, splitting at a fixed late time a, the early integral is finite and the tail bound has the factor sqrt(int_a^T Z), arbitrarily small. For a history with Q→infinity one obtains o(sqrt Q) rather than just O(sqrt Q).

A stronger necessary high-speed gate on that same singular hypothesis is possible even with the past action in the cutoff:
  H(t)=H0 (Z/Z0)^(1/8) sqrt(1+Q(t)/nu³).
For any a≤t<T*, Cauchy with dQ=wD_h dt and the original kinetic clock bounds
  int_a^t w |P_l| ≤ C_data sqrt(int_a^t Z) sqrt(int_a^t (1+Q/nu³)dQ).
The last factor is O(1+Q(t)). Divide by Q(t), then pass t→T* and a→T*; the early finite piece vanishes and the energy tail tends to zero. Hence the entire adaptive low donor action is o(Q). No derivative of H is required: this is a pointwise exact tensor partition, not a moving storage. H is defined from the real past Q, not a future maximum. The corresponding exact complement satisfies
  int w P_HH-B_mem = Rsharp-int w P_l ≥ Q-o(Q)-S_h(0)
along a singular path, and has liminf normalized by ell at least the coefficient of section 1. A fixed H0 costs less; the adaptive result distinguishes progressively faster actual high-speed donors. This is a necessary localization of the expensive source, not a proof of its cumulative upper bound. In particular o(Q) is not automatically o(ell) if Q≫ell.

## 3. Preserve the prior disjoint spectral and temporal ledger
The existing exact pressure ownership from HH_PRESSURE_DONOR_REGENERATION_DYNAMIC_SECTORS.md is retained, in its stated arbitrary complete-prefix scope: paid deep-trough time set first, then disjoint low output, extreme output, low and extreme donors on the remaining output, old upper-donor heat, remote HH, truly fresh extreme-frequency pairs, far spatial kernel. These have uniformly finite weighted absolute action using their original clocks. The surviving near spatial middle/high component is not declared paid. At genuine complete record endpoints,
  Rsharp=int w P_paid + int w P_remaining-B_mem,
and the first integral is O_data(1)=o(ell) if ell→infinity. No reopening them or spending their budgets twice. Retain the exact shared signed material response (section 6 of that report), not an isolated geometric brake. Its pressure square is positive before all cross responses; no sign proof for the complete surviving contraction.

Independently, the fixed-anchor unconditional reduction in FRESH_PRESSURE_DUHAMEL_COMMON_OBJECT_AND_MEMORY.md gives a scale-free fresh formulation even without p gates. Let v=exp(-nu t L)u0, r=u-v=int_0^t H_(t-s)N(s)ds on this SAME evolution. The old-containing pressure donor action is absolutely integrable (for a smooth initial datum, grad v bounded; use the known finite kinetic clock to pair against the actual q_h). For sufficiently large M, h exceeds the bounded old velocity so q_h(v)=0. With Hbar=int_0^1 Dq_h(v+theta r)dtheta, G_i=H_(t-s_i)N(s_i),
  Rsharp=-int w(t) int_(0,t)^3 <grad p[G_1 tensor G_2],Hbar(t) G_3> ds_1 ds_2 ds_3 dt -B_mem+O(1).
The gradient-solenoidal inner product reduces to the exact projection-Hessian commutator; the real time ordering, actual tensor and all three Duhamel slots remain. No bound of the evolving Hbar, no pressure/velocity decorrelation and no fixed scale exponent are assumed. The near-middle remaining pressure can alternatively be taken in this representation by subtracting the finite paid original pressure action once. The replacement of Hbar r=q_h(u) by q_h(r) is NOT justified on arbitrary scales; previous fixed-p estimates are not imported.
The speed split in section 2 and the existing Fourier ownership are separate exact partitions of the SAME pressure, not disjoint additions. They can be used as alternate tests; do not sum overlapping low-speed and low-frequency claimed savings. To combine them a new bound for their intersections, with actual non-solenoidal clipped stress and moving masks, would be necessary. Thus the real unresolved target is a normalized signed remainder of the same original full pressure-memory functional, not a new unrelated bound.

## 4. CORE relaxed scalar stress test: not a real NS path
No deduction of the upper o(ell) from scalar clocks and the signed ledger alone is valid. For T=1 take Z=M=(1-t)^(-1/2), Z0=1, A=a Z³, U=U_*+4nu/Z, with a large enough for U A≥Z². Then U'=-2nu Z and Z'=2P-2nu A with P=(nu a+1/4)Z³. Choose B=b Z⁵≥A²/Z, b≥a². The ordinary kinetic clock and int A/Z² are finite. A relaxed stock S_h=S0>0, J_h=j0/Z, D_h=d Z² satisfies the scalar signed entropy ledger by setting P_h=D_h+h'J_h. It gives
  Q=2d log(1+log Z), Rsharp=2d ell+O(1).
Select d large enough to meet the explicit lower coefficient; all scalar variables are merely formal and not instantiated by an actual coupled u,p. One can give pressure norm surrogates with the correct basic product exponents, but this is NOT an exact physical pressure reconstruction. It does not violate the continuum regularity conjecture; it demonstrates why the two signed scalar laws plus finite clocks do not prove the desired upper. The same data scaling does not refute the claim, whose constants depend on the fixed datum. Prior genuine Schwartz local witnesses also reject universal instantaneous pressure dominance, not the desired cumulative bound on one fixed fluid.

## 5. Conclusion / next obligation
Proved an explicit scale-free critical coefficient and a necessary asymptotic localization of the pressure donor with actual kinetic cost. The previous universally paid sectors are lower order at the new log-log scale. No proof of lower-order fresh near-middle pressure minus actual memory, no claimed cancellation of that leading coefficient. A successful proof must exploit actual signed rearrangement of the remaining true Reynolds tensor (or another genuinely sufficient explicit deficit), not just count modes, match dimensional clocks, or assume a future norm bound. GLOBAL REGULARITY OPEN.
