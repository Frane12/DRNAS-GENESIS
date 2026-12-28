# Exact structural separation: critical force action on Tao's actual singular chain
28 Dec 2026. **PROVED for the actual Tao local cascade; independent CORE audit; original NS global regularity still OPEN.** No new dissipation budget or 3/4 D3 debit. Distinct from numerical finite cascade comparison.

Source: Tao [arXiv:1402.0290v3](https://arxiv.org/pdf/1402.0290), Theorems 1.5, 3.2 and 3.3, Section 4 equations (4.1)–(4.4), Section 6 equations (6.3)–(6.6). Section 4 allows real even normalized solenoidal Schwartz packets (the Fourier transforms are real, supported in pairs of disjoint balls). The paper's finite-time blowup operator uses the Section 6 hierarchy, not the practical two-scale numerical parameters. Viscosity 1 in the theorem extends to any prescribed nu>0 by u(t)=nu v(nu t), because C is bilinear.

## 1. Frozen state/history: exact directional variation

Write N=-Pi div(u tensor u), F=C(u,u)-N. Use the same frozen reference Z0>0, h0>0, actual running record M, X=M/Z0, w=1/(1+log X), h=h0 X^(1/4), S_h=int (|u|-h)_+^3/3, J_h=int (|u|-h)_+^2, q_h=(|u|-h)_+^2 u/|u|. These functions are defined continuously at u=0. Let H(u,M)=w S_h. At fixed M the Fréchet differential, for smooth perturbations, is
  D_u H(u,M)[F]=w <q_h,F>.
In the actual history M(t) is a running maximum. For an instantaneous right flow direction v at a fixed state and record, the one-sided derivative of M is 1_{Z=M}(2<Lu,v>)_+. Hence
  d_+ H(v)=w<q_h,v>-(w² S_h+wh J_h/4)1_{Z=M}(2<Lu,v>)_+/M.
The difference of the Tao and NS directional derivatives is exactly
  w<q_h,F>-(w² S_h+wh J_h/4)1_{Z=M}([Z'_NS+2<Lu,F>]_+-[Z'_NS]_+)/M.
It is NOT generally equal to the full one-sided derivative along F alone, because the positive part is not linear. The formula covers off-record intervals, active records, tangencies and returns. In the actual time integral the absolutely continuous record has its full Stieltjes memory. No frozen threshold is fitted anew.

For every smooth field the spatial contraction is
  <q_h,N>=-<q_h,(u.grad)u>-<q_h,grad p>=P_h,
because the full advective contraction is the integral of a divergence, zero (not true separately for partial donor tensors). The viscous term is -D_h with
  D_h=nu int [((s-h)_+²/s)(|grad u|²-|grad s|²)+2(s-h)_+ |grad s|²], s=|u|.
Both terms are nonnegative, defined by continuity where s=0. The full modified ledger is dH=w(P_h-D_h+<q_h,F>)dt-dB_mem with dB_mem=(w²S_h+whJ_h/4)dlogM. Native projection and quadrature errors must not be deleted.

Frozen mixed N64 numerical t=0 (h0=.0010416388093293931, no new data): both Z' directions are negative (Z'_NS approximately -.002936459, 2<F,Lu> approximately -.25283558), so memory rate zero. Even parity makes physical P_h=0 exactly. Physical viscosity contributes approximately -5.24767147e-7, native viscous quadrature correction +1.70782889e-10; nonlinear native defect roundoff. Added critical F action approximately +7.80577022e-4. Thus observed NS decrease at t=0 is viscosity, not a separately demonstrated universal pressure brake. The modified increase is F overwhelming that viscosity, despite its negative enstrophy contribution. Numerical magnitudes are not strict interval certificates for the frozen Fourier quadrature.

## 2. New direct selective logarithmic necessity (both B and actual C)

This proof does not assume annular freshness, event disjointness, fixed p, lower energy bound, future regularity, or any of Proposition 6.3's checkpoint times. U=||u||², Z=||grad u||², A=||Lu||². Work on arbitrary finite smooth prefixes. Split only the first nonlinear donor pointwise:
  u=u_l+u_h, u_l=min(s,h)u/s, u_h=(s-h)_+u/s.
Then ||u_l||∞≤h, ||u_h||9=||(s-h)_+||9. Both split pieces need not be solenoidal. For B use the explicit advective pair before Leray; in the enstrophy test Lu is solenoidal. Hölder, homogeneous Sobolev and interpolation give
  |<Lu,N>| ≤ h sqrt(Z A)+||u_h||9 ||grad u||_(18/7) sqrt A
            ≤ h sqrt(Z A)+C||u_h||9 Z^(1/3) A^(2/3).
This is an exact split of the original transport; no viscosity is consumed a second time.

For the actual C use (4.1), with lambda=gamma^n and a finite fixed set of indices/shifts. Each L2-normalized dilated packet satisfies ||psi||1=O(lambda^(-3/2)), ||psi||_(9/8)=O(lambda^(-7/6)). The time-dependent u_l coefficient is bounded by Ch lambda^(-3/2), the u_h coefficient by C||u_h||9 lambda^(-7/6). The other donor pairs with the actual u on its wavelet support; the Lu test coefficient is bounded by C lambda² times the L2 norm of u on its test packet support. Finite shifts imply all participating scales comparable; finite-overlap weighted Cauchy applied to the two actual shell factors yields sums of lambda³ and lambda^(10/3) times the squared L2 shell norms, respectively. All scales including negative n are covered by homogeneous norms. Thus
  |<Lu,C(u,u)>| ≤ C_C [h sqrt(Z A)+||u_h||9 Z^(1/3) A^(2/3)].
The constants can depend on the fixed C and packets. This is not a bound for an arbitrary energy-neutral modification.

For either equation, use Z'=2<Lu,nonlinearity>-2nu A. Young absorbs the two terms in this SAME enstrophy equation (for example one nu A per term), yielding
  Z'/Z ≤ C nu^(-1) h² + C nu^(-2) ||u_h||9³.
Here Z>0 on nonzero finite-energy smooth fields. The scalar Sobolev estimate for g=(s-h)_+^(3/2) is
  ||u_h||9³=||g||6²≤C||grad g||2²
           =(9C/4) int (s-h)_+ |grad s|²≤C nu^(-1) D_h.
This is a functional inequality comparing the already-defined D_h, not allocating D_h to a second dissipative term or assuming it has a finite integral.

On record-active times M=Z and M'>0, 0≤w≤1 and h²=h0² sqrt(Z/Z0). Since U'=-2nu Z in both unforced NS and the actual averaged equation, int sqrt Z ≤ sqrt(T U0/(2nu)). On all other times dM=0. Integrating gives the uniform finite-prefix law
  log(1+log(M(t)/Z0))
    ≤ C nu^(-1) h0² Z0^(-1/2) sqrt(T U0/(2nu))
       + C nu^(-3) int_0^t w D_h ds.
This is a *necessary* divergent selective critical cost along any singular path with unbounded enstrophy. It does NOT give an upper bound on this cost for true NS. It handles arbitrary deep troughs, incomplete stages, and all record events without counting them, and holds for arbitrary fixed h0. The low sector is genuinely energy-paid, independent of maximum future norm. The full protected 3/4 D3 is untouched.

## 3. Actual singular-chain discrimination, no formal scalar surrogate

Select the actual permitted even Schwartz packets of Tao Section 4 and its prescribed datum psi_{1,n0}, with hierarchy chosen by the theorem. Heat preserves even vector fields and C takes values in their even span; uniqueness/mild formulation preserves parity throughout the maximal smooth evolution. In fact the stipulated real Fourier transforms and real-valued physical packets imply even spatial components. The true pressure p=R(u tensor u) is even; grad p odd, q_h even. Hence P_h=0 for ALL times of this modified trajectory. The physical true NS transport N is odd on this even state, but C is even. This parity is not preserved by original NS in general; no symmetry of arbitrary fluids is asserted.

For completeness the actual local cascade has the H1 continuation implication. From (4.1), finite overlap and one donor controlled by lambda^-1 ||u||H1 at high scales,
  ||C(u,u)||H^(s-1)≤C_s ||u||H1 ||u||H^(s+1/2), s≥1.
Low scales use the bounded L2 norm and the decaying lambda^(5/2). Pairing in H^s and interpolation gives a bound by C_s ||u||H1 ||u||H^s^(1/2) ||u||H^(s+1)^(3/2), with inhomogeneous low frequencies controlled by U. Young with viscosity and Gronwall propagate H10 on bounded H1 finite intervals. Local existence of the H10 mild problem follows by heat contraction from the H10-to-H9 bilinear bound (or the H1/H^(s+1/2) estimate with s=9.5). Thus the theorem's lack of a global mild solution for its selected datum implies finite maximal T* and unbounded Z before it. This argument does not infer DRNAS stopping times from Tao's globally assumed Proposition 6.3.

Consequently as t→T*,
  int_0^t w D_h ds → +infinity
by section 2. Since P_h=0, dB_mem≥0, H>=0, the exact entropy equation gives
  int_0^t w<q_h,F> ds = H(t)-H(0)+int_0^t wD_h ds+B_mem([0,t])
                     ≥ c_C nu³ log(1+log X(t))-C_data,
which tends to +infinity. This is the actual signed integral (not absolute action or only a limsup). At every smooth instant <u,F>=0, since both N and the actual C satisfy kinetic cancellation. The same energy-neutral donor necessarily supplies unbounded weighted critical action on this particular theorem-admissible singular chain. Its Rsharp=-B_mem≤0, so bounded-above physical Rsharp by itself would give a false continuation assertion for the modified equation only if the extra F term were illegally dropped. For true unforced NS the identity instead gives Rsharp=H(t)-H(0)+int wD_h, so a uniform upper bound for Rsharp does imply bounded M, and a singular NS path requires Rsharp→+infinity. The latter is a necessary condition, not a proof that this cannot occur.

## 4. Separate exact local opposite selective-entropy signs on R³

CORE constructed a rigorous continuum witness, using the actual Section 6 coefficient circuit, not retuning the frozen numerical datum. Select even normalized Schwartz packets psi1 and psi2 on disjoint allowed Fourier ball pairs in a common annulus, where every frequency of psi1 has strictly greater radius than every frequency of psi2. Let psi2 be the normalized sum of symmetric spatial translates ±R of a base even packet (support unchanged); place psi3 similarly at ±3R on a disjoint frequency support. Psi4 arbitrary on its disjoint support. Use u=a psi1+b psi2, with a,b positive rational coefficients. All packets remain allowed by Tao. At scale n=0, the actual circuit exactly gives
  C(u,u)=epsilon(-ab psi1+a² psi2)+epsilon² exp(-K^10) a² psi3.
All other monomials vanish (disjoint supports). On this even datum P_h=0. The signed C enstrophy contribution 2epsilon a²b (||grad psi2||²-||grad psi1||²) is strictly negative. Thus at initial record M=Z both unforced and modified Z' are negative and M'=0.

For q_0=|u|u, spatial separation and Schwartz tail decay give, as R→∞,
  <q_0,psi1>→a² J1, <q_0,psi2>→b² J2, <q_0,psi3>→0,
where J1=||psi1||3³>0 and J2 tends to 2^(-1/2)||basepsi2||3³>0. Choose b/a a sufficiently large rational ratio to make b J2>a J1 strictly, and then choose a sufficiently large fixed rational R. It follows that <q_0,C(u,u)> is strictly positive. Dilate to integer scale n as in (4.1): C work against q_h scales as gamma^(4n) times a positive expression tending to the above q_0 work since h0 gamma^(-3n/2)→0. D_h is O(nu gamma^(7n/2)); for sufficiently large n it is dominated by that positive work, with h0 fixed, while the actual NS D_h remains strictly positive. Thus the original NS critical entropy derivative is strictly negative and the actual modified one strictly positive at the very SAME smooth finite-energy datum, and for a short interval by continuity. Rational wavelet amplitudes and a strict analytic sign proof are available; a literal finite rational Fourier series is periodic, not a nonzero finite-energy Schwartz datum on R³. We do not present this as a certified rational Fourier evaluation of the frozen numerical mixture or as the singular theorem datum.

## 5. Numerical limits

The frozen finite two-scale local cascade has support within the n=0 and n=1 allowed annuli, invariant under heat and truncated C. Thus Z≤gamma²(1+eps0/2)² U0=2.8224 for the frozen experiment with U0=1 and gamma=1.4. Its Z0≈1.211051; a second doubling would require Z≥4.844204, mathematically impossible in this experiment regardless of run length. An infinite-cascade comparison would require a separately defined operator/initial numerical protocol; do not silently add scales. The independent analytic singular-chain result above uses the genuine infinite hierarchy. Retain all finite-grid FAILs and no claims of a certified successive regeneration sequence.
