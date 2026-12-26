# CORE: complete quartic triad regeneration, verified finite same-fluid interval

## Exact commutator and complete time derivative
Let D_u v=u·∇v, N=−Leray D_u u, L=−Δ, w=w(L/R) real self-adjoint Fourier multiplier, R=M/U, S_w=<N,w u>. On smooth unforced histories w commutes with Leray, D_u skew-adjoint, so
    S_w=−1/2 <u,[w,D_u]u>,
    S_w′=−<u_t,[w,D_u]u>−1/2<u,[w_t,D_u]u>−1/2<u,[w,D_(u_t)]u>.
The commutator is self-adjoint; both endpoint derivatives combine into its first term exactly. Insert true u_t=N−νLu. The two N terms are signed quartic, full Leray pressure-projected; no sign assumed. The ν terms and moving multiplier remain separately signed. Below exact physical recurrence evaluates the whole expression, not a surrogate.

## Exact periodic 2D3C family (not an assumption for general 3D)
Take advector coefficient i b e1 at p=(0,3,0) and conjugate. Passive e3 coefficients i C_(m,j) at (m,3j,0), m=1,2, j∈Z, and conjugates. Real field u=(−2b sin3y,0,w(x,y)); pressure zero in THIS family. Full NS gives
    b′=−9νb,
    C_(m,j)′=mb(C_(m,j−1)−C_(m,j+1))−νλ_(m,j) C_(m,j), λ=m²+9j².
All generated modes are retained; each m sector remains invariant but not truncated in j. Define real signed edges F_(m,j)=2mb C_j C_(j+1). The complete energy exchange and quartic coherent history are
    (C_j²)′=F_(j−1)−F_j−2νλ_j C_j²,
    F_j′ = 2m²b²(C_j²−C_(j+1)²+C_(j−1)C_(j+1)−C_j C_(j+2))
               −ν(9+λ_j+λ_(j+1))F_j.
No cubic absolute value. Complete weighted source S_w=Σ_j F_j (w_(j+1)−w_j). At active records R=c=Z/U, k=c′/c=g+2νc,g=Z′/Z, w_j=λ_j/(λ_j+c), w_j′=−k w_j(1−w_j). Thus
    S_w′=Σ F_j′(w_(j+1)−w_j)+Σ F_j(w_(j+1)′−w_j′).
The quartic part is exactly the sum of both nonlinear commutator contributions above. All generated adjacent edges contribute to F′ even where F(0)=0. Pressure-zero base is exact full PDE, not a conditional truncation.

## Positive actual refill AND adverse protected deficit
Take b=1,ν=1/100,C_(1,0)=1,C_(1,1)=1,C_(2,0)=7,C_(2,1)=3, other passive modes initially zero. Exact raw moments U=122,Z=666,A=4974,B=49278,P=774,GA=13050. Exact g=12071/5550>0, j=9190298/3084709, n=192776937/77117725, protected excess n−νj−g=41400788/140328975>0.
  S_w=1485796355361/60347895121 (>24.62051)
  S′_quartic=1331825978670246/6211097519585 (>214.42683)
  S′_viscous=−9568593881946/1508697378025 (<−6.34228)
  S′_moving=1168742703983484407418603/182093422276760780232050 (>6.41836)
  S′_total=758185309194778661006325835161/3534615419814203505084322550 (>214.50291)
  (S_w/U)′=3146256657169086268452168711/1767307709907101752542161275 (>1.78025).
Actual intermediate band λ∈(8,15) includes advector λ9 and both j=±1 passive families. At t0 signed nonlinear energy source into this band P_mid=86; derivative quartic=640, viscous=−556/25, full =15444/25=617.76>0 (the new outgoing edges to j=±2 are counted). Thus real intermediate refill is strong and growing while the protected deficit becomes MORE negative, not only a mask effect. All strict on some actual finite interval by smoothness; no monotonicity extrapolation.

## Verified regeneration through zero with record and adverse deficit
Freeze b=1,ν=.01,C_(1,0)=8,C_(2,0)=5,C_(2,1)=2. Parameter d=C_(1,1). Exact rational interval in d∈[−10837/10000,−10835/10000] proves endpoint S_w(left)<−.00081222, S_w(right)>.00078760, uniformly
  .748396<g<.748536,
  .779254<n−νj−g<.779576,
  215.9713<S′quartic<215.9773,
  −.53498<S′visc<−.53452,
  2.61924<S′moving<2.62272,
  218.0556<S′<218.0655,
  1.14555<(S_w/U)′<1.14562,
  580.3695<P_mid′<580.3720.
IVT produces an exact boundary datum with S_w=0 and strict positive derivative, with genuine signed depletion/refill elsewhere. More strongly the LEFT endpoint itself is verified through a nonzero finite time: d=−10837/10000, h=10^−5. No time reset, no assumption of crossing.

Weighted ℓ¹ norm ||C||_w=Σ2^|j| |C_j|. Heat semigroup contractive and shift operator norm ≤4, b(t)≤1, so Gronwall/mild gives on [0,h]
    ||C(t)−C(0)||_w ≤ [4mh/(1−4mh)] ||C(0)||_w + νh||λ C(0)||_w = E_m,
using e^x≤1/(1−x) for 0≤x<1. E1<.000409680,E2<.000727258. Each coefficient satisfies C_j(t)∈C_j(0)±E_m/2^|j|; b(t)∈[1−9νh,1]. This controls ALL generated modes. Sum moment/edge intervals over j=−6…6. For moment p≤3, tail geometric ratio from j=7 is ≤(8/7)^6/4<2/3, hence each omitted tail ≤12 E_m² λ_7^p/4^7 (factor2 conjugates, two signs, geometric factor3). For edge tails, every C_(j+s), |s|≤2, bounded by E_m/2^(|j|−2), |j|≥7. Sum both signs with polynomials of degree≤4 using geometric ratio≤2/3; H=6 E_m²/4^5 bounds such common squared products. Therefore omitted |F|≤2mH, |F′quartic|≤8m²H, |F′visc|≤ν(9+2λ_8)2mH; for P and GA multiply by 18·7+9 and 2λ_8² respectively (same geometric sum bound for increasing polynomials). Moving-weight tail ≤|k|/2 times F tail. Checker propagates exact rational interval arithmetic.

Obtain for ENTIRE [0,h]:
  .746925<g<.749868,
  .774958<n−νj−g<.783838,
  215.8226<S′quartic<216.1261,
  −.53878<S′visc<−.53041,
  2.58011<S′moving<2.66132,
  217.863<S′<218.257,
  1.14435<(S_w/U)′<1.14682.
Here using R=c is justified by validated g>0 on [0,h], since initial record M(0)=Z(0) and Z strictly increasing. One can first compute with c=Z/U independent of record and then infer they agree, avoiding circularity. Starting S(0)=−.0008122273899755355… exactly rational, the enclosing derivatives prove S_w crosses strictly once in (3.72,3.74)×10^−6 and remains positive growing to h. Thus actual true same-fluid moving transfer regeneration on verified finite physical time while full protected deficit decreases (n−νj−g>0). The generic infinite-time issue is unchanged.

## Genuine pressure, full R³ compatibility, and correct quartic localization factor
Perturb coefficients by tiny nonzero iσ e2 at (1,0,0) and iσ e1 at (0,0,1), plus conjugates. Full field genuinely 3D, q=(1,3,0) pressure projection nonzero; all strict initial signs persist. Endpoint d signs persist, so exact boundary root retunes by IVT. Smooth PDE dependence ensures a fixed neighborhood of this boundary has true local regeneration. For finite h result above, a sufficiently small perturbation of fixed left datum preserves strict signs on the whole compact interval (initial endpoint margin and final positive S need no imposed crossing).

For actual R³ replace each wave by small Fourier compact bump (as previous note) with true P_ξ and conjugacy, common profile f=check φ. Quadratic, cubic, quartic integrals after volume normalization carry C2=∫f²,C3=∫f³>0,C4=∫f⁴, respectively, including Leray in quartic pressure terms. The limiting extra projection at zero interaction output poses no issue: N has exact divergence multiplier ξ, vanishing there. Rescaling overall amplitude by C2/C3 matches all normalized cubic-to-quadratic rates and viscosity, but the normalized quartic term carries η=C2 C4/C3²≥1 by Cauchy. IMPORTANT: do not claim exact torus quartic decimals on R³. Here S′quartic>0 uniformly and the middle refill derivative quartic positive, hence factor η≥1 can only preserve/strengthen their respective true limiting derivative signs; viscous and moving terms share the matched cubic factor. Thus pressure-bearing compact R³ profiles realize actual local regeneration via parameter IVT, with strict g and adverse protected deficits on same smooth history. To transfer fixed h finite trajectory as well, use established slow-envelope flat-core localization of smooth periodic amplitude-dependent histories; transition volume arbitrarily small, full residual O(L^-1) in W^{m,p}, p>3, true R³ solution close uniformly on compact time via mild projection. This yields finite h strict signs after sufficiently flat/large localization, not a claim of exact identical R³ time decimals. No fixed-data infinite tower.

## Limits
A positive actual moving refill can grow, cross zero and coexist with adverse protected record deficit, even with exact commutator quartic signs and full dynamics. This disproves universal pointwise margin inferred just from positive refill or its derivative. No estimate here forces arbitrarily many such regenerations or finite-time singularity, and the target cumulative record deficit D≥Φ(F+)−C remains open; finite local costs may be swallowed by data-dependent C. No new formal positive viscosity, no use of J_E/A beyond true protected identity, no extra D3 debit.
