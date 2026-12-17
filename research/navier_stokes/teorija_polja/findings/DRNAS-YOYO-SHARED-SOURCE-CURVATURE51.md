# P0 YO-YO — shared-source curvature, exact weighted joint bound and obstruction (51)
17 December 2026. Start HEAD cfcd1f83e8f9fbf5538680e7222b18a6130bbae2; prewrite HEAD fb5afbbc2e0ccf8db4f20f06fb3bd6a24f73a951. Target the actual paired-square difference of SIGNED-CUMULATIVE-SQUARE50. Read canonical P0, #416 RHYTHM24/25, concurrent rev3.44 signed overlap and sharp-tail ledger (preserved; distinct). Do not count the old evolved cases as new runs. No claim of literature novelty or general R3 regularity.

## 1. EGZAKTNO: a common-source square before discarding either signed channel
Retain physical L2 definitions of 48–50, smooth finite-energy unforced solenoidal NS on regular intervals. A=-Delta, Lambda=sqrt(A), N=P(u cross omega), r=Au-beta omega-c u, R=||r||, S=||N||, a=r/R, b=N/S, eta=<a,b>, D=1-eta^2>0. Restrict to R,S>0 and |eta|<1; no division through zero angle denominators. In the retained periodic model use the fixed retained solenoidal projector throughout. Distinguish the diagnostic squares Bminus,Bplus from material energy and RAW08 B_hi.
As in 50, V=-Q-2 beta P((omega.grad)u), f=Lambda^-1 V/R, j=-nu Lambda^-1 Q/S. Let
  kappa=S/(nu R), l=Lambda a, m=Lambda b,
  h=(f-kappa j)/(2nu)=-beta Lambda^-1 P((omega.grad)u)/(nu R), J=j/(2nu),
  d=2 kappa-eta(1+kappa^2),
  U=l-kappa m-h,
  Z=(1-eta kappa)(l-h)+(kappa-eta)m.
Here h is a Hilbert-space vector, not the scalar normalized helicity of 47.
Using B=Bminus-Bplus and the exact sum of heat, V and Q minus Gamma of 50, direct substitution f=kappa j+2nu h gives
 D B/nu = L0+2<Z,J>-d||J||^2,
 L0=eta(||l||^2+||m||^2)-2<l,m>+2<m-eta l,h>+eta||h||^2.
Expanding the squares verifies d L0+||Z||^2=D||U||^2. Consequently the following polynomial identity holds EVEN at d=0:
   d B = nu ||U||^2 - (nu/D)||d J-Z||^2.
For d!=0, this is
   B = (nu/d)||U||^2 - (nu d/D)||J-Z/d||^2.
All U,Z,J have units inverse length in the Hilbert norm; d,D,kappa dimensionless; B inverse time. This joint identity uses the actual common quadratic source, not independent maxima of Bminus and Bplus.

## 2. Cumulative result and its exact domain
For any regular subinterval with the stated angle denominators, integration gives the unconditional weighted inequality
   int_s^t d B <= nu int_s^t ||U||^2.
On a positive-curvature interval d>0 it gives
   int_s^t B <= nu int_s^t ||U||^2/d,
with the exact nonnegative subtraction nu int d||J-Z/d||^2/D available. On d<0 the same formula gives a LOWER bound, not an upper bound. Holding l,m,h,eta,kappa fixed, the quadratic dependence on J is then convex with positive leading coefficient; no finite maximum follows from this Hilbert algebra alone. At d=0 the direct formula with L0 and linear term remains valid. This is an algebraic obstruction, not an assertion that arbitrary J is realizable by a fluid. In particular do not split at d=0 and silently divide by it.
If beta=0, h=0 and U=-(Lambda/(nu R))(u_t+nu mu u)=-||u|| Lambda partial_t(u/||u||)/(nu R); the new upper bound involves normalized spatial shape-action, not an additional physical energy sink. Ordinary int nu Y dt<=E0 does not by itself control this normalized shape-action or the sign of d.
Link to the actual concentration criterion of 46–47: with chi and rho as there, g=P/(2nu E mu^2)=kappa eta chi(1-rho^2), since ||r||^2=2E sigma^2(1-rho^2). If eta>=0 and d>0 then kappa eta<2, so g<2chi(1-rho^2). In particular when chi<=2, d>0 entails g<chi+2 (and if eta<0 then g<=0): the concentration gate is already closed in that restricted regime. The new positive-curvature estimate is not a proof of the required large-data high-production bound. To use it in 50's weighted critical-clock criterion one needs an independently finite and sufficiently small accumulated upper bound for z'=Dgeom+B+Gamma, including all negative-curvature intervals. No such general bound has been proved. A decline of angle by itself is insufficient for H1 continuation.

## 3. Analytic countercontrol to universal nonpositive joint accumulation
Use the actual full T3 invariant NS class of 50 with initial even field u=(cos y,0,cos x(1+e cos 2y)), e=+1 or -1, normalized periodic means. This is a new observable on the already studied analytic data, not another evolved experiment. At t=0 alpha=beta=eta=0, mu=9/5, R^2=16/5, S^2=1/4+e/4+e^2/8, Q=-V. By parity Qz=Hz=0, Gamma=||Lambda^-1 V||^2/(2RS), hence
  B=(<N,V>-||Lambda^-1 V||^2/2)/(RS).
Here V=-2e sin x(cos y-cos 3y)e_z, N=sin x[(1+e/2)cos y+(e/2)cos 3y]e_z. Therefore <N,V>=-e/2 and ||Lambda^-1 V||^2=e^2(1/2+1/10)=3/5. For e=-1, B(0)=1/sqrt(10)>0, and for e=+1, B(0)=-2sqrt(2)/5<0, for every nu>0. Local smooth existence and continuity give strict cumulative integrals of either sign on actual short solution intervals. No universal nonpositive B integral even near initially zero angle.

R3 localization requires care: Lambda^-1 V has an order-zero multiplier discontinuous at the zero output frequency, so the naive periodic localization norm is NOT sufficient. Let Psi be the odd mean-zero periodic vector potential of the even e=-1 field. Use u_L=curl(chi_A(x/L) Psi), chi_A=phi(y)phi(x/A)phi(z/A) with nonzero real even nonnegative compact smooth phi, A here an aspect parameter (not the operator -Delta), fixed during L->infinity. Then u_L is smooth compact solenoidal even, so alpha=beta=eta=0 exactly. For fixed A put I_m=int chi_A^m. The finite-carrier expansion with the O(L^-1) total-curl correction gives L^-3 R_L^2->I2 R_0^2, L^-3 S_L^2->I4 S_0^2, L^-3<N_L,V_L>->I4<N_0,V_0> (use continuity of the projected-divergence symbol at zero). For the inverse-gradient norm, write V=2 P div M(u), M=sum_j partial_j u tensor partial_j u, and let M0 be the mean of the periodic stress. The correction to M(u_L) is o(L^1.5) in L2, so applying the bounded order-zero projected-divergence/inverse-gradient multiplier preserves the error. Nonzero carrier terms converge by dominated convergence at their carriers; cross carrier pairings vanish because their Fourier envelopes separate in the scaled variables. The zero carrier of M(u_L) contributes explicitly:
  lim L^-3 ||Lambda^-1 V_L||^2
  = I4 ||Lambda^-1 V_0||^2_mean + 4 int |P_xi M0 xi/|xi||^2 |hat(chi_A^2)(xi)|^2 dxi.
Unitary Fourier convention. M0=diag(1/2,0,7/4), so the y-axis is an eigenaxis. Under the change of variables xi=(z1/A,z2,z3/A) the probability density |hat(chi_A^2)|^2/I4 becomes the fixed product of the one-dimensional squared Fourier-envelope densities (with the Jacobian). The multiplier converges to zero almost everywhere as A->infinity, since xi becomes parallel to the y-axis for z2!=0, and is bounded by ||M0||. Dominated convergence therefore makes the extra nonnegative norm contribution less than (1/5) I4 for sufficiently large fixed A. For this A and sufficiently large finite L the numerator of B is positive: its scaled limiting value is at least I4(1/5-1/10)>0. Negative phase analog has a strictly negative numerator even including the nonnegative zero-carrier correction. This is a genuine smooth finite-energy R3 adverse initial datum, and actual local smooth NS gives positive cumulative B on a short interval. No global trajectory or singularity asserted. NS scaling u_lambda=lambda u(lambda x,lambda^2 t) at fixed nu preserves the dimensionless integral B dt while absolute energy and absolute energy loss scale lambda^-1. Thus a vanishing uniform modulus for the positive signed B integral depending ONLY on absolute energy loss across all data is impossible. Does not disprove fixed-data or scale-invariant bounds involving other dynamical stocks.

## 4. Executed independent finite tests and scalar archive reanalysis
Local check.py used 10000 seeded exact rational 4-vector Hilbert algebra fixtures, including nonzero helicity-correction vector h. Verified the polynomial weighted identity in every case; 7714 d>0, 2267 d<0, 19 d=0; all exact identities and appropriate inequality directions passed. Also exact rational numerator and inverse-gradient norm for the two analytic phase controls above. These tests are algebra, not PDE simulations or an independent continuum certificate.
New diagnostic evaluated from the previous 50 archive_results.json (same four retained N96 TG checkpoints, artifact16982212996), and previous control_results.json. No fresh Fourier field computation or re-download of old bytes. The TG curvature and observed joint balance:
| t | d | Bminus-Bplus |
|---|---:|---:|
|0|-1894.12088603|+17.35005343|
|.140914875|-101.61583356|+34.43517191|
|.204498416|-11.49720430|+1.05895737|
|.247460268|-2.29994003|-8.93120589|
All four sampled d<0; the positive-curvature upper estimate cannot be used there. Four nodes do not establish continuous sign or cumulative integrals. Previous 50 finest scalar ODE evolutions, new extraction of B integral on [0,.25] and [0,4], respectively: e=-1 nu=.05 +.0965246223/-.3997870951; e=-1 nu=.2 +.0668932281/-1.3094797682; e=+1 nu=.05 -.1391015920/-1.9197390863; e=+1 nu=.2 -.1379063078/-2.4988693920. These are previous related numerical T3 histories with earlier grid/dt limits, not new executions. No R3 numeric threshold transfer. Analytic sign proof does not depend on these numerical controls.
Local check.py SHA256 079dd46c4314f5ceb70e3a63f38bc7f27c4a6846a9e9fbcd2e4153e303c930d6, results.json a18c875839fbcf6d06816c4b3dd05de94777ea2496c1315dec74bf0b4fe4d781. No binary upload claimed.

## 5. Operations and next
Verified start and prewrite HEAD, canonical directive, #416 RHYTHM24/25 and latest documents rev3.44. The five priority campaign runs49648202110/49648784770/49649696068/49654108754/49660793690 have unchanged 14/10/17/12/1 success jobs and 54 artifact IDs. RECORD49 run49777187164 four jobs success, recovery49753901034 success, RHYTHM16 run50065099119 prior success/skipped; scoped artifact IDs/digests unchanged. Start HEAD push-run query empty; not exhaustive Actions enumeration. No repeat old logs or native job, no new DNS/native CORE/NEMESIS/NHC (NOT_RUN), no schedule/index/proof-memory edits. No new compatible later TG states or completed matched-Re CLOCK holdout; historical CLOCK inventory remains incomplete.
The exact weighted inequality is proved; the needed unweighted upper bound on the joint source for arbitrary late records is not. Anti-loop: do not keep trying to make the convex negative-curvature branch concave by rewriting the same squares. Next target is the complete signed z'=Dgeom+B+Gamma coupled to concentration, or an unnormalized stock estimate that avoids artificial angle-denominator singularities and controls actual growing records. Global R3 regularity OPEN.
