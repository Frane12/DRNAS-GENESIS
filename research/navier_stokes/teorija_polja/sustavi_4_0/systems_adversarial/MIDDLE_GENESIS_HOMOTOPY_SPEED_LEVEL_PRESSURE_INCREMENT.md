# GENESIS — critical-distance pressure: moving speed levels and same-fluid local increments

31.12.2026. Continuation of [G1–G7](MIDDLE_GENESIS_HOMOTOPY_CRITICAL_DISTANCE_SIGNED_P3.md). Full unforced incompressible R³ NS. Fixed ν>0. No new Gram probes; all estimates are for the existing signed p3 work. One fluid, one energy, all returns. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Exact signed split by speed gradients, not a discontinuous vector mask

Notation r=|u|, n=u/r on r>0, X=||∇u||₂², E=||u||₂²/2; L3=∫r³/3. Use
\[
 f_M(r)=\begin{cases}r^3/3&r\le M,\\Mr^2/2-M^3/6&r>M,\end{cases}
 \quad \Phi_M=\int f_M(r),\quad \Psi_M=L_3-\Phi_M .
\]
Then ∂_u f_M=min(r,M)u and ∂_u(L3−f_M)=(r−M)_+u. Both convex C¹ scalar radial functions with bounded local second derivatives. Hessian of f_M tangential min(r,M), radial min(r,M)+r1_{r<M}; hence 0≤D_lo≤2MX. D_hi=D−D_lo≥0. Smooth approximation to kink; at level sets gradient of r zero a.e. on plateau, so no artificial delta.

Take M constant first. Full NS tested against these two complementary vectors:
\[
 \Phi_M'+\nu D_{\rm lo}=J_{\rm lo},\quad
 \Psi_M'+\nu D_{\rm hi}=J_{\rm hi},\quad J_{\rm lo}+J_{\rm hi}=J_3 .
\]
Exact by spatial div u=0:
\[
 J_{\rm lo}=-\int\min(r,M)u\cdot\nabla p
 =\int_{r<M}p\,u\cdot\nabla r,\qquad
 J_{\rm hi}=-\int(r-M)_+u\cdot\nabla p
 =\int_{r>M}p\,u\cdot\nabla r. \tag{L1}
\]
Note this is not the previous G6 mask on |u|u: it is a complementary **signed speed-gradient** decomposition, no interface flux omitted. The lower test keeps a saturated linear response in the high-speed zone. Ordinary kinetic energy gives 0≤Φ_M≤ME and \(\nu\int_a^b X=E(a)-E(b)\), so
\[
 -ME(a)\le\int_a^b J_{\rm lo}\le ME(b)+2M[E(a)-E(b)]\le2ME(a). \tag{L2}
\]
This linear M bound is on the signed integral, not total variation. It improves G6's M^(4/3) price for the exact amended signed split. At a hypothetical first critical εc, put d=|ε−εc| and Q=log(1/d); take M(d)=o(Q) in fixed physical units. From G4–G5 the high term retains coefficient 1/223 of Q.

## 2. Adaptive velocity boundary tied to the same fluid's available energy

For any positive, nondecreasing absolutely continuous M(t), full chain rule adds
\[
 \Phi_M'+\nu D_{\rm lo}=J_{\rm lo}+M'(t)\int (r^2-M^2)_+/2 .
\tag{L3}
\]
The high complement has the opposite term. Both are kept and sum to the original p3 law. Thus ∫J_lo≤L3(b)+2ν∫MX. This is an upper bound because M'≥0 and the omitted signed contribution is nonpositive on the low side. It is not a two-sided bound for variable M.

For completed observation at common H, let m(t)=E(t)−E(H). For 0<α<1, η>0, Emax>0 and fixed M0>0, define
\[
 M_\eta(t)=M_0\left(\frac{E_\max+\eta}{m(t)+\eta}\right)^\alpha,\qquad
 \nu\int_a^H M_\eta X\,dt=M_0(E_\max+\eta)^\alpha\int_0^{m(a)}\frac{ds}{(s+\eta)^\alpha}
 \le \frac{M_0(E_\max+\eta)}{1-\alpha}.
\]
Uniform as η↓0 on all regular family members. Φ_M(H)≤L3(H) uniformly in the safe basin. Therefore
\[
 \boxed{\int_a^H J_{\rm lo}(M_\eta(t))\le L_3(H)+2M_0(E_\max+\eta)/(1-\alpha).} \tag{L4}
\]
At η→0 use dominated convergence in L1 on each completed smooth path in the pressure representation (L1); if m=0 for an interval, X=0 a.e. and finite-energy u=0 on that interval. Thus the remaining high work has a uniform-in-parameter lower bound B−O(1) even with this increasingly high adaptive velocity threshold. This is an observation over a completed interval, not a prediction using unknown E(H). Nonmonotone speed and zone migration fully retained; only actual kinetic energy clock is monotone. No uniform cap on the high component yet.

## 3. Couple the same pressure to local velocity increments

Checked primary [Constantin, Local formulae for the hydrodynamic pressure (2014), Theorem 1 and (37)–(39)](https://web.math.princeton.edu/~const/presf.pdf) and [Pressure, Intermittency, Singularity (2023), Theorem 4, (45)–(55), Theorems 8–12](https://arxiv.org/pdf/2301.04489). His criteria are conditional, not global estimates. We use the exact local representation, with a smooth radial average to control the common far part directly by energy.

Let θ≥0 be a fixed C_c^∞(1,2) density with ∫θ=1, and ℓ>0 independent of x at each time. Define βℓ(x)=∫θ(s) average_{|e|=1}p(x+ℓs e) ds, πℓ=p−βℓ. For solenoidal smooth finite-energy u canonical p=R_iR_j(u_i u_j), choose v=u(x) in Constantin's sphere identity *before* radial averaging. Then πℓ is exactly a signed integral of squared longitudinal increments over spheres plus their traceless angular quadratic over balls |z|≤2ℓ, with positive radial weight w(s)=∫_{max(1,s)}^2 θ(a) da. Explicitly
\[
 \pi_\ell(x)=\int_1^2\theta(a)\,\fint_{S^2}(e\cdot\delta_{\ell a e}u)^2\,de\,da
 +\frac1{4\pi}\int_{|z|\le2\ell}w(|z|/\ell)
 \frac{(3\hat z_i\hat z_j-\delta_{ij})\delta_z u_i\,\delta_z u_j}{|z|^3}\,dz .
\]
Here δ_z u=u(x+z)−u(x); no absolute value until after the two signed parts are summed. In particular |πℓ|≤C_θ S2(x,ℓ), where S2=(4π)^−1∫_{|z|≤2ℓ}|δ_z u|²/|z|³. This is exact pressure of the whole u, not a model whose outside velocity is removed. 

For β use Newton's spherical mean formula: set
\(G_\ell(z)=\int_1^2\theta(a)[4\pi\max(|z|,a\ell)]^{-1}da\).
It equals a constant inside ℓ, the Newton kernel outside 2ℓ, and is smooth in z (θ supported strictly in (1,2)). Gℓ(z)=ℓ^-1G1(z/ℓ), ∇³G1 bounded. Consequently βℓ=∂ijGℓ*(u_i u_j) and ||∇βℓ||∞≤Cθℓ^-4 ||u||₂², including the contact term through exact averaging. For any M(t), |(r−M)_+u|≤r² gives
\[
 \left|\int_a^H-\langle (r-M)_+u,\nabla\beta_\ell\rangle\,dt\right|
 \le C_\theta E_\max^2\int_a^H\ell(t)^{-4}\,dt. \tag{L5}
\]
No derivative in time of spatial smoothing: only instantaneous pressure work. Choice ℓ(t)>0 measurable; no x-dependent ℓ (would introduce spatial derivatives). Thus on every regular component approaching εc, for constant M=o(Q), ℓ^-4=o(Q) over fixed horizon (or adaptive M from L4 and ∫ℓ^-4=o(Q)),
\[
 \nu^{-3}\int_a^H J_{\rm hi}^{\pi_\ell}
 \ge B-\operatorname{o}(Q)-O_a(1),\qquad
 B=\nu^{-2}\int_a^H D\ge Q/223-O_a(1). \tag{L6}
\]
At fixed thresholds the errors are O(1). Scales can tend to zero and amplitudes to infinity together in the specified rates (dimensionless Q, fixed units). No physical hard length cutoff asserted.

## 4. Remove *all* pressure modes that depend only on speed

For a.e. λ>0 the speed-level surface bounds the finite-measure superlevel domain; smooth H^s u→0 at ∞, regular values by Sard. Divergence theorem gives \(\int_{r=\lambda}u\cdot \nabla r/|\nabla r|\,dS=0\) (opposite orientation to outward is immaterial). Coarea then rewrites exactly
\[
 J_{\rm hi}^{\pi_\ell}=\int_M^\infty\int_{r=\lambda}
 \pi_\ell\,u\cdot\frac{\nabla r}{|\nabla r|}\,dS\,d\lambda
 =\int_{r>M}(\pi_\ell-\varphi(t,r)) u\cdot\nabla r.
 \tag{L7}
\]
For bounded measurable φ this follows directly; extends by L² for integrable pairings. Thus even a very large pressure constant on each speed level contributes **zero** to this signed work. The necessary mechanism is pressure differences across the same level with the directional crossings of that level, not pressure magnitude itself. No assumption that the actual flow is aligned or pressure constant on levels.

Use the conditional mean of πℓ given r with respect to the finite measure r1_{r>M}dx (t fixed) to minimize \(\mathcal A_{\ell,M}=\inf_\varphi\int_{r>M}r|\pi_\ell-\varphi(t,r)|² dx\). Measure is finite as ∫r1_{r>M}≤2E/M. Empty set gives zero; conditional mean exists by L²; can take jointly measurable representatives by conditional averaging on rational speed intervals and limits. Critical points of r have no crossing and don't invalidate coarea. Smooth prefixes ensure all integrals finite at fixed ℓ. This is merely the orthogonal subtraction of functions whose signed work is identically zero, **not an extra independent pressure/Gram budget**.

Let \(D_\parallel=\int r(n\cdot\nabla r)^2,\ D_m=\int r|\nabla r|²,\ D_{\rm dir}=\int r³|\nabla n|²\). Since div(rn)=0 and n is unit, |div n|²≤2|∇n|², so D_parallel≤D_m and ≤2D_dir. As D=2D_m+D_dir, D_parallel≤(2/5)D. Cauchy in joint space-time, *after* exact cancellation:
\[
 \left|\nu^{-3}\int_a^H J_{\rm hi}^{\pi_\ell}\right|^2
 \le \frac25 B\,\mathcal C,\qquad
 \mathcal C=\nu^{-4}\int_a^H\mathcal A_{\ell,M}.
 \tag{L8}
\]
Using L6 (positive for small d) yields **necessary** \(\mathcal C\ge(5/2)B-o(Q)-O(1)\), hence
\[
 \boxed{\liminf_{\epsilon\uparrow\epsilon_c}\frac{\mathcal C}{\log(1/|\epsilon-\epsilon_c|)}\ge\frac{5}{446}.} \tag{L9}
\]
Proof: (B−e)^2/B≥B−2e; e=o(Q)+O(1), B≫e. This uses full D once. All donor redistribution occurs in πℓ, and bounded far work is separately subtracted once. Equivalent sufficient target on just one sequence is \(\mathcal C=o(Q)\) (or leading coefficient strictly <5/446), also implied by \(\nu^{-4}\int_a^H\int_{r>M} r S2(x,\ell)^2=o(Q)\). Signed work could be smaller than Cauchy; proving an upper on signed L7 directly remains enough. 

Compare with Constantin's 2014 Theorem 4: a conditional weighted local pressure smallness test similarly acts on high speed regions. L4, L7–L9 instead track the signed common observation budget, exact saturated boundary and all speed-level-neutral pressure; L9 is a logarithmic family necessity, not a new unconditional regularity theorem.

## 5. Genuine compact smooth initial countertest to automatic speed-level cancellation

To ensure the remainder isn't identically zero by incompressibility, take a smooth cutoff χ=1 on B2, compact support, and
\[
 u_0=A\,\nabla\times(0,0,\chi(x)(x_2+x_2²/2-x_1³/3)).
\]
Inside B2, u0=A(1+x2,x1²,0), div zero. Full Poisson gives Δp0=−4A²x1 there, harmonic right side. For |x|+2ℓ<2, spherical mean satisfies (ρ² f'(ρ))'=ρ² mean(Δp0)=−4A²x1ρ², f(0)=p0(x), f'(0)=0. Thus mean p0=p0−(2/3)A² x1ρ² exactly and
\(\pi_\ell(0,x)= (2/3)A² x_1\ell²\int_1^2 s²\theta(s)ds\).
At x=0, ∇|u0|=A e2, ∇πℓ is a nonzero multiple of e1 (A>0). The gradients are independent; on a small box coordinate chart (r,x1,x3), πℓ varies along speed levels on positive measure. Hence the conditional variance \(\mathcal A_{\ell,M}>0\) for M<A/2 at t=0. Smooth full solution retains transversality for small positive times; local chart gives positive lower variance on a smaller compact box uniformly over that time interval, regardless of the exterior contribution to the conditional mean. Choose A sufficiently small for prior p3 basin, so this is a genuinely globally regular legal R³ initial field, not a fake singular construction. This example certifies nonzero residual, NOT any sign of its total work.

NS scaling \(u_\lambda(t,x)=\lambda u(\lambda²t,\lambda x)\), \(p_\lambda=\lambda²p(\lambda²t,\lambda x)\) at same ν: E scales λ^-1, while ∫ r|πℓ−φ(r)|² dxdt (minimized in φ) is invariant when M→λM, ℓ→ℓ/λ and interval scales λ^-2. Thus ordinary energy smallness by itself cannot force all such critical-scale pressure variances to vanish. Scaling leaves the fixed compact initial homotopy; not a counterexample to its desired sublogarithmic bound.

## Status

DOKAZANO: L1–L5 exact moving speed boundary and paid signed lower-amplitude/averaged pressure; L7–L8 exact flux cancellation and directional bound on same trajectory. L6/L9 necessary **conditional on a first nonregular parameter**; all A/B. Explicit legal field falsifies automatic identical vanishing of local level variance. No numerical simulation in this step. 

OPEN: upper of L7/L9 from full evolution (regeneration of non-neutral pressure increments in high-speed crossing zones). We have not proved sublogarithmic cap and do not infer it from Constantin's conditional theorem, from compactness, or from scaling. The global observation proof stops at this one target, ¾D₃ untouched.
