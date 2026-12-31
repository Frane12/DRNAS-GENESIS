# Branch A: same-center outer energy and persistence across ancient slices

**DOKAZANO conditional on the Branch A ancient-profile reduction**, not an exclusion of A. GLOBAL REGULARITY — OPEN; B unchanged; ¾D₃ untouched. No new simulation or independent-agent PASS is asserted.

Base: [terminal Hessian ring and Poisson-source gate §5](https://github.com/Frane12/DRNAS-GENESIS/commit/e4098b6ee3166f7e9d12509abc283c7b84168341), verified main 55a1a79b. This addition uses the actual pressure-selected subsequence and center, rather than recentering at a separate kinetic-energy maximizer. All formulas first use ν=1.

## 1. Weak critical space of the actual ancient field

Let U be the nonzero canonical smooth ancient velocity obtained in §5, with U in L⁶, bounded on compact time intervals, and
\[
\|\nabla U(s)\|_2^2\le A(-s)^{-1/2}\quad(s<0).
\]
Increase A if necessary on bounded intervals near 0. Write N=Π((U·∇)U). Sobolev, Hölder and the bounded Leray projection yield
\[
\|N(s)\|_{3/2}\le C A(-s)^{-1/2}.
\]
The canonical projected equation is mild: on finite intervals the Duhamel formula follows in distributions, with no free harmonic gradient. The homogeneous heat term from -T vanishes locally (even in L⁶) as T→∞ by \(\|U(-T)\|_6\le C\sqrt A T^{-1/4}\). For each t≤0 split the nonlinear representation at lag H>0. The heat map L^{3/2}→L² has norm \(Ch^{-1/4}\) and L^{3/2}→L⁶ has norm \(Ch^{-3/4}\). Since \((-t+h)^{-1/2}\le h^{-1/2}\),
\[
\|U_{\rm recent}(t)\|_2\le C A H^{1/4},\qquad
\|U_{\rm old}(t)\|_6\le C A H^{-1/4}.
\]
The two integrals converge in their indicated spaces. The identity U=U_recent+U_old is distributional and thus a.e. Chebyshev at amplitude a>0, splitting the level set at a/2, gives
\[
|\{|U(t)|>a\}|\le C(A^2 H^{1/2}/a^2+A^6 H^{-3/2}/a^6).
\]
Choose H=(A/a)² (A>0 for nonzero U). Hence \(\sup_{t\le0}\|U(t)\|_{L^{3,\infty}}\le C A\). This is weak L³, NOT strong L³. No finite global L² of U was assumed.

## 2. Published weak-endpoint compactness excludes a zero blow-down

Primary source: Albritton & Barker, *On local Type I singularities of the Navier-Stokes equations and Liouville theorems*, [arXiv:1811.00502v2, §4, Proposition 4.2 and proof of Theorem 4.1, pp. 10–11](https://arxiv.org/pdf/1811.00502#page=10); [journal DOI](https://doi.org/10.1007/s00021-019-0448-z). The scaled amplitude is the one in (4.12), not the apparent missing factor in the displayed (4.1).

Suppose some λ_k→∞ has λ_k U(λ_k·,0)→0 in distributions. Define \(V_k(x,t)=\lambda_k U(\lambda_k x,\lambda_k^2 t)\) for -1<t<0. They are mild, globally bounded on compact times, with initial weak L³ bound CA at -1. They belong to the weak L^{3,∞} class used by the paper (its mild-solution observation following (4.12)); the heat correction is in the energy class. The compactness and terminal-trace convergence in (4.17)–(4.20) give a weak L^{3,∞} limit with terminal value zero, hence bounded near t=0 by Prop. 4.2. But a fixed point (x_*,s_*), s_*<0, with |U|>0 produces values of V_k of size λ_k |U(x_*,s_*)| at (x_*/λ_k,s_*/λ_k²)→(0,0). Persistence of singularities (Prop. 2.3 and the final argument of §4) contradicts boundedness of the limit. The same proof applies to a subsequence of scales; it does not require full-sequence convergence or strong L³. This is a use of the published proof, not a purported proof of the general Liouville conjecture.

## 3. Necessary two-sided large-radius energy on the SAME pressure-active core

Define \(F(K,t)=\int_{|y|<K}|U(y,t)|^2dy\). The Lorentz estimate gives \(F(K,t)\le C K\) uniformly t≤0 (layer-cake with split amplitude of order A/K). If some \(K_k\to\infty\) had ε_k=F(K_k,0)/K_k→0, take \(L_k=\min(\sqrt{K_k},\epsilon_k^{-1/2})\) (use √K_k when ε_k=0), and λ_k=K_k/L_k. For any fixed M, eventually λ_k M≤K_k and
\[
\|\lambda_k U(\lambda_k\cdot,0)\|_{L^2(B_M)}^2
\le \lambda_k^{-1}F(K_k,0)=L_k\epsilon_k\to0.
\]
This is the forbidden zero blow-down. Therefore there are c>0 and K_* such that
\[
\boxed{cK\le F(K,0)\le CK\quad(K\ge K_*).}
\]
In particular a finite collection of spatially isolated active cores with sublinear cumulative kinetic energy cannot constitute this ancient profile. More precisely, for a fixed B>2C/c, the same profile must satisfy \(F(K,0)-F(K/B,0)\ge cK/2\) on every sufficiently large multiplicative annulus. Hölder gives \(\int_{K/B<|y|<K}|U(y,0)|^3dy\ge c'>0\); summing disjoint annuli yields a logarithmically divergent cumulative L³ integral. No pointwise 1/|y| claim, radial symmetry or remote donor sign follows.

## 4. New persistence identity: this outer component cannot be manufactured only in the final finite ancient window

For any finite s<t≤0, the full mild equation implies
\[
U(t)-U(s)=(e^{(t-s)\Delta}-I)U(s)-\int_s^t e^{(t-r)\Delta}N(r)dr.
\]
The homogeneous H¹ estimate (by Fourier multiplier |1−exp(−h|ξ|²)|≤√h|ξ|) bounds the first term in L² by √(t−s) ∥∇U(s)∥₂. This applies to U(s)∈L⁶∩Ḣ¹, not requiring U(s)∈L². On [s,t] the gradient bound is finite by compact-slice regularity, including near 0. For the second term heat smoothing gives L² norm at most
\[
C(t-s)^{3/4}\sup_{r\in[s,t]}\|\nabla U(r)\|_2^2 .
\]
Thus all pairs of finite ancient slices differ by an actual L² velocity. In particular
\[
\left|\sqrt{F(K,t)/K}-\sqrt{F(K,s)/K}\right|
\le K^{-1/2}\|U(t)-U(s)\|_2\to0,
\]
uniformly on any compact time interval. Moreover \(D_\lambda[U(t)-U(s)]\to0\) in global L², since its norm is λ^{-1/2}∥U(t)-U(s)∥₂. Every distributional blow-down subsequence of the outer velocity has the same limit at all fixed finite ancient times; this is a statement about slices, NOT the time-scaled flow.

The critical exterior energy therefore persists back through every finite slice of the same ancient fluid. It is not created by the final local signed pressure pulse alone. This is compatible with decay of the pointwise velocity as t→−∞, since the radius limit and the infinite-time limit need not commute.

## 5. Original units and a falsification gate for NEMESIS / GENESIS

Use \(R=R_n\), \(\ell=K\nu^2/R\), \(U_n=\nu u/R\), same centers x_n and terminal t_n as the pressure-ring proof. Exactly
\[
K^{-1}\int_{B_K}|U_n(y,0)|^2dy
= (\nu^2\ell)^{-1}\int_{B(x_n,\ell)}|u(t_n,x)|^2dx.
\]
Compute at fixed dimensionless K, take n→∞ on the active subsequence, THEN grow K. Taking K→∞ at finite n (finite energy of the original field) gives zero trivially and proves nothing. Test the same centers at fixed offsets τ, and subtract inner from outer cumulative energy rather than resetting center. Whole-space or properly controlled expanding boxes are needed; the existing periodic finite controls remain REFINE.

**Sufficient new target to exclude A:** prove, from the original full 3DNS and its one energy budget, sublinear cumulative energy at expanding radii of the actual pressure-selected limit, on the same subsequence. Equivalently obtain one zero distributional blow-down of that limit. The persistence calculation shows it suffices to do this at any fixed finite ancient slice of the nonzero profile. No limiting-adjoint identification is necessary. A finite-energy bound of the original fluid alone does not give this, and the critical tail can cost a geometrically small original kinetic energy as ℓ shrinks. The first unproved inequality is \(\liminf_{K\to\infty}K^{-1}F(K,t)=0\), not the heat estimate or the no-zero-blow-down criterion.

**Status:** weak-L³, two-sided outer-energy necessity, annular lower bound, slice persistence are conditional rigorous consequences of §5; physical depletion OPEN; numeric replication OPEN; A and B OPEN. No new dissipation credited.
