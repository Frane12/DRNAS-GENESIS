# Causal viscous response with one physical ledger and pair geometry

Scope: smooth unforced solenoidal Navier–Stokes on R³, initially finite energy and sufficiently regular (e.g. H^m, m>=4) on each compact smooth strip. All identities below are continuum identities on the existing smooth lifetime, not a proof of extension of that lifetime. The forced periodic TG audit bac9f81c4c76a108af143a05c43fe52e9ff07a22 motivates the order of effects only; do not assume its measured delays or signs for general data.

## 1. Exact signed causal energy account at every spatial frequency

Use unitary Fourier transform, a(k)=2 nu |k|², U=hat u, e=|U|²/2, T=Re(conj(U).hat b), b=Leray(u cross omega). Then e_t+a e=T, ∫T dk=0. For arbitrary s<t,
$$
e(t,k)=e^{-a(t-s)}e(s,k)+\int_s^t e^{-a(t-r)}T(r,k)dr.
$$
Integrating the *one actual* viscosity account gives
$$
\int_s^t a e(r,k)dr=(1-e^{-a(t-s)})e(s,k)+\int_s^t(1-e^{-a(t-r)})T(r,k)dr.
$$
No absolute values on signed transfers. At k=0 the identity is continuous. For prescribed force add Re(conj(U).hat f) to T and distinguish its contribution to total energy. Integrating over k reproduces the energy identity: the same dissipation is used, not a second budget. For arbitrary disjoint future intervals I_j, a single signed injection T(r,k) is multiplied by weights \int_{I_j \cap[r,\infty)} a exp(-a(t-r))dt whose sum is <=1. This is an exact causal book-keeping rule through any number of reactivations. Net signed earlier feeding and later negative transfers can cancel; it does not bound total positive variation T_+ or imply a universal turning time. For a finite cutoff K the high-mode stock obeys E_>K'=Pi(K)-nu Z_>K, not Pi-2nu Z_>K in the convention Z=||omega||².

## 2. Carry the SAME causal law into the critical pressure and pair budget

Y=∫ |u|³/3, r=|u|, xi=u/r off zeros. Define g=√(2/3) r^(1/2) u, so ||g||²/2=Y. This is a nonlinear change of variable, not a new independent velocity field or additional energy. To avoid a singular derivative at u=0, use g_eps=√(2/3) a^(1/2) u, a=(r²+eps²)^(1/2), eps>0, and let eps↓0 only on smooth strips. For any direction v, s=u.v, c²=2/3, exactly
$$
|Dg_eps v|²=c²(a|v|²+s²/a+r²s²/(4a³)),
$$
$$
g_eps.D²g_eps[v,v]=c²(r²|v|²/(2a)+(1/a-3r²/(4a³))s²)\ge0.
$$
The two quadratic expressions sum to the Hessian of |g_eps|²/2. All coefficients are nonnegative since a²>=r². Their limits off r=0 are
$$
|Dg v|²=\frac23 r|v|²+\frac56 r(xi.v)²,\qquad
g.D²g[v,v]=\frac13 r|v|²+\frac16 r(xi.v)².
$$
256 exact integer regression checks of the regularized identity supplied in companion JS (multiply by 6a³); proof is the direct chain rule, not enumeration. At r=0 both summed limiting quadratic forms are zero. On a compact smooth strip the regularized forms are dominated by C(r+eps)|∇u|². The pressure term g_eps.Dg_eps grad p tends to r u.grad p; one may pass by dominated convergence on strips with bounded u and adequate Sobolev regularity. Thus
$$
D_3=nu\int r(|∇u|²+|∇r|²)
=\underbrace{nu||∇g||²}_{D_g}
+\underbrace{nu\int [r|∇u|²/3+r|∇r|²/6]}_{D_c}.
$$
Both D_g,D_c nonnegative. They partition the *same* critical viscous term, not new physical energy loss. In particular retain the previously assigned weak-sector debits from D3, and apply this split to the **full representation** before allocating; never append D_g or D_c on top of existing D3 debits.

For positive eps the exact PDE is
$$
(g_eps)_t-nu Δg_eps=N_eps=-u.∇g_eps-Dg_eps∇p-nu\sum_j D²g_eps[∂_j u,∂_j u].
$$
With force add +Dg_eps f. The nongradient remainder is signed by frequency, even though its global contraction g_eps.D²g_eps is nonnegative. Nonlinear transport is globally conservative in the g_eps quadratic energy, but is not sign-definite by frequency. In the limit define N=g_t-nu Δg via distributions, use bounded frequency cutoffs (g in H¹, g_t in L² on smooth strips), then convergence in H¹ for g_eps and L² for its time derivative follows from C¹ chain rule and dominated convergence. The energy-mode causal formula is valid in local frequency L² and integrated pairings (H¹/H^-1), with e_g=|hat g|²/2 and T_g=Re(conj(hat g).hat N). Global \int T_g = W3-D_c where W3=-∫r u.grad p. The latter is exactly the pressure budget previously symmetrized into two-point form. It is not replaced by an unsigned norm. The separate frequency-wise curvature term can be kept regularized if its pointwise limit is not integrable. Thus
$$
Y'+D_g+D_c=W_3.
$$
The unweighted energy identity and this critical identity are not two independent finite reservoirs.

## 3. Positive heat-response partition; no arbitrary latency

For any delay theta>=0, define
$$
Q_theta(t)=\int(1-e^{-2nu |k|²theta})e_g(t,k)dk
=\int_0^theta nu||∇e^{nu sΔ}g(t)||²ds.
$$
The second expression is exact free heat response **of the current stock**, not an actual future NS dissipation guarantee. The actual subsequent nonlinear injections obey section 1 with T_g. Both Q_theta and Y-Q_theta are nonnegative, total Y. Their D_g portions are the complementary modal weights 1-exp(-a theta), exp(-a theta). For m=1-exp(-a theta), its exact physical-time balance is
$$
Q_theta'+\int m a e_g=\int m T_g+theta'\int a e^{-a theta} e_g.
$$
A time-dependent theta therefore contributes the exact moving-weight term; the complementary account has its opposite. For any finite partition by ordered delays, nonnegative differences of exp(-a theta) telescope and sum <=1. Thus the active heat budgets can be distributed across scales without double counting. Curvature and pressure sources must retain their signed modal weights and all moving terms; only their unweighted joint curvature contraction is nonnegative.

The pairing with geometric storage uses |δg|² >= (r+s)|δu|²/3 (square and expand; follows from original |δ(√r u)|² >= (r+s)|δu|²/2). With c0=3/(8π), rho=|x-x'|, w=(r+s)/2 and q=n.δu,
$$
F_geo=c0\iint χ w q²/rho³\le(3c0/2)\iint χ |δg|²/rho³.
$$
At fixed ell with χ supported rho<=2ell, the right side is bounded by
C\int log(1+ell²|k|²)e_g dk: angularly average 1-cos(k.y), use min((rho |k|)²,1), split at rho=|k|^-1. Conversely if χ=1 up to ell the increment multiplier is comparable to this log. Exact identity log(1+ell²k²)=\int_0^infty exp(-s/ell²)(1-exp(-s k²)) ds/s, hence the dominating stock is a positive superposition of Q_{s/(2nu)}. It has a logarithmic, not finite-mass, weight near zero and cannot be billed as a disjoint physical dissipation. This connects the pair geometry directly to the delayed heat response while preserving the previous exact signed material identity for F_geo and F_sep (commit 50091e16). It is not a new proved global bound for growing frequencies.

## 4. New closed energy-clock sector for the joint pair stock including compression memory

No norm of the flow map is needed on the following subset. Let M_pair=max previous rho^-3 as in 50091e16, and B_pair=M_pair-rho^-3>=0. The nonnegative stocks are F_geo above and
$$
F_sep=(c0/3)\iint χ w |δu|² B_pair.
$$
Take *any measurable pair sector* A(t), with exact actual history, where w<=K_g(t,rho), w rho³ B_pair<=K_m(t,rho); nonnegative radial envelopes. Let F_geo,A,F_sep,A designate the integrals restricted to A. Assume χ∈[0,1] supported rho<=2ell(t). By the segment formula and Jensen,
$$
\int_{S²}\int_{R³}q² dx dσ(n)\le rho² (8π/15)||S||²
= rho² (4π/15)Z.
$$
Indeed q/rho is the segment mean of n.S.n; the angular fourth moment is (4π/15)(δ_ij δ_kl+δ_ik δ_jl+δ_il δ_jk), and tr S=0 yields 8π/15. The integrated identity ||S||²=Z/2 follows by solenoidality and integration by parts. The second angular moment is (4π/3)δ_ij. Similarly ∫_{S²}∫ |δu|² <=rho²(4π/3)Z, by the angular second moment. Nonnegativity permits enlarging the restricted integral after removing the bounded radial factors. Consequently, with **explicit coefficients**,
$$
F_{geo,A}+F_{sep,A}\le Z\int_0^{2ell(t)}rho [K_g(t,rho)/10+K_m(t,rho)/6]d rho.
$$
If that single radial integral is <=A0 uniformly (e.g. variable radii and envelopes chosen with that budget), then
$$
\int_0^T (F_{geo,A}+F_{sep,A})dt\le A0 E0/nu
$$
for every T in the smooth lifetime, independent of resolution, number of scales, and number of approach/separation records. This is a **closed cumulative stock/exposure bound** on the stated sector, not a bound for its positive time variation or a proof of the strong compression-record source. It uses the original global strain/energy account only once with the combined coefficient. The actual memory can be arbitrarily large outside the sector; do not assume the envelopes hold globally. A moving sector's derivative and cutoff terms remain in the earlier full signed material balance.

## 5. Remaining obstruction, not renamed as a theorem

The exact heat law proves what earlier signed feeding leaves for later viscous response and does not rely on monotone behavior or a forced TG latency. The new critical-variable split and pair stock sector allow common accounting. But neither the spectral pressure source nor the strong weighted pair compression/gradient/pressure terms are proved bounded by the correct remaining budget, and no global bound on the logarithmically weighted heat stock follows. The existing F_geo+F_sep material cancellation is retained with all moving/mixed terms, not substituted with a positivity claim for every frequency. In particular, the free heat response of a snapshot cannot be asserted as a lower bound for actual subsequent NS dissipation: later signed transfers may reduce the stored mode energy. General closure d(J_++F)/dt<=CZ or O(1+L²) remains open.
