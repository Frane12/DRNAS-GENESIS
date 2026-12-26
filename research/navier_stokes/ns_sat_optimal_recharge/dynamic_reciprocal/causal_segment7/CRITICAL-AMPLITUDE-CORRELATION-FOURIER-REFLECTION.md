# Critical amplitude correlation: exact radial removal, center-frequency and angular reflection
25 Dec 2026. Preserve 3/4 D3, no free dissipation. For smooth solutions on R^3 away from coincident endpoints and finite compact radial shells. No real-space or Fourier absolute values before the exact covariance reductions.

Let C=A(sk)−(As)(Ak) be the actual pressure covariance, A=A_{ρ,n} centered chord averaging, s=n·Gn, k=n·K^0n. For any actual smooth weight Λ(m,ρ,n), split
Λ_iso(m,ρ)=average_{S²} Λ(m,ρ,n), Λ_ang=Λ−Λ_iso.
For any radial Λ_0(t,ρ) (e.g. a normalized compactly supported center average of Λ_iso; no infinite-volume mean needed on R^3), Λ_sp=Λ_iso−Λ_0. Then
∫ Λ C dm dΩ=∫ Λ_sp C dm dΩ+∫ Λ_ang C dm dΩ.
The ENTIRE radial term vanishes by the exact earlier solenoidal reflection b8cb8b5c4e1dccb500c3f721400238d260e34939. Since C is even in n, the odd part Λ_ang(n)−Λ_ang(−n) integrates to zero too. Do not equate angular mean-zero with a zero correlation.

## Exact weighted covariance operator
At fixed ρ,n and finite center cutoffs, A is self-adjoint,
∫ Λ C = ⟨s,[M_{AΛ}−A M_Λ A] k⟩.
This includes the actual spatial change of weight; M means multiplication. The exact operator decomposition is
M_{AΛ}−A M_Λ A = M_{AΛ−Λ}+M_Λ(I−A²)+[M_Λ,A]A.
No replacement of a variable Λ by its mean. AΛ−Λ and the commutator quantify actual center variation; remaining angular correlations are kept below. This is exact equality only.

## Additional Fourier cancellation for nonconstant center weights
To avoid letters k for both scalar and frequency, use frequencies κ,ℓ, ξ=κ+ℓ, pressure source f_p=tr G², q̂_p(ℓ)=|ℓ|² p̂(ℓ). Let J(z)=sinc(ρz/2) and
M(κ,ℓ,n)=J(ξ·n)−J(κ·n)J(ℓ·n),
T(n)=(1/3−(ℓ·n)²/|ℓ|²)M(κ,ℓ,n), ℓ≠0.
Covariance Fourier interaction = i(κ·n)(û(κ)·n) q̂_p(ℓ) T(n). Fourier convention constants cancel consistently. The zero pressure-Hessian Fourier mode is zero. Weighted center integral uses actual Λ̂(−ξ,ρ,n); all complex phases retained.
Because û(κ)⊥κ, rotation Rκ by π around κ flips û·n and preserves κ·n. For this complete directional pair use
Λ_+=(Λ̂(n)+Λ̂(Rκn))/2, Λ_-=(Λ̂(n)−Λ̂(Rκn))/2, and T_± similarly. The angular integral is exactly the integral of
 i(κ·n)(û·n) q̂_p [Λ_+ T_- + Λ_- T_+].
For angular-isotropic center weights Λ_-=0. If ℓ parallel to κ (including ξ=0), T_-=0 exactly, hence entire spatially isotropic weight interaction disappears even if center frequency is nonzero. No helical or phase approximation. On R^3 interpret the formulas via smooth Schwartz approximation and then finite-shell convergence. For general angular deviation only the reflected difference couples to even T; reflected symmetric/antisymmetric pairs are not independent budgets.
Only AFTER this symmetrization, we may quantify the remaining directional symbol. |J|≤1, |J′|≤ρ/4 from its chord integral. With η=|P_{κ⊥}ℓ|=|P_{κ⊥}ξ|,
| (1/3−(ℓ·n)²/|ℓ|²)−(1/3−(ℓ·Rκn)²/|ℓ|²)|≤4η/|ℓ|,
|M(n)−M(Rκn)|≤ρη,
|T(n)−T(Rκn)|≤min(8/3,8η/|ℓ|+(2/3)ρη).
This is a genuine factor of transverse CENTER frequency for spatially isotropic weights, useful in low-center/high-pressure sectors. No division by angle or velocity. It is not small when η≈|ℓ|≈ρ^−1, which remains in the actual critical correlation. For angular weights with ∂n, Λ̂(n)−Λ̂(Rκn) equals the integral of the actual spherical derivative along a connecting arc; no sign constraint or universal bound is inserted.

## Actual amplitude divided difference is gradient-driven
For frozen positive cap W, h(u)=m(|u|)u, m(r)=r²/(r+W). Dh symmetric and nonnegative. Fundamental exact divided-difference matrix C_h(U,V)=∫_0^1 Dh((1−θ)U+θV)dθ, δh=C_h δu. No division by |δu| or transverse speed.
m′=1−W²/(r+W)²∈[0,1], r m″=2r W²/(r+W)³≤8/27. For unit inputs v,w,
D²h[v,w]=m′[(e·w)v+(e·v)w+(v·w−(e·v)(e·w))e]+r m″(e·v)(e·w)e,
e=u/r. Thus norm≤3+8/27<4, also across u=0 by continuity. Along actual material or center change
D C_h=∫ D²h((1−θ)U+θV)[(1−θ)D U+θ D V]dθ,
so ∥D C_h∥≤2(|DU|+|DV|), uniformly in amplitudes and frozen W>0. Actual material DU,DV contain full pressure and viscosity, not bounds on speed. At fixed cutoff this ensures spatial derivative of amplitude itself carries only endpoint gradients, not extra powers of amplitude. For variable W retain its derivative.
The genuine longitudinal axial coefficient in current ledger Λ_ax=2k_A Ce b/ρ, Ce divided difference of scalar h(s)=s³/(s+W) for positive speeds, k_A=13/4. Ce≤U+V, |∂_{U,V}Ce|≤1 (h″≤2). Hence ∇mΛ_ax=(2k_A/ρ)[b ∇m Ce+Ce ∇m b], ∇m b=−(n·δG)/ρ. In the actual vector geometry the derivative of n and full C_h contractions must also stay in the budget. At fixed m,ρ tangent η⊥n,
∂η b=−η·δu/ρ−n·(G_x+G_y)η/2,
∂η(n·u_x)=η·u_x+ρ n·G_xη/2, ∂η(n·u_y)=η·u_y−ρ n·G_yη/2.
These are literal derivatives of full pair geometry, with no axis assumption for endpoint velocities. The axial scalar coefficient by itself is not a formula for the complete 3D critical weight. They identify which actual relative gradient and amplitude factors enter the correlation cost. A bound on ∇Ce does not imply a bound on Ce δG/ρ² or on the critical center/angular derivative through arbitrary scales.

## Ledger status
Radial (and odd direction) covariance contribution zero exactly, no viscous debit. The center-isotropic collinear sector zero exactly even for nonzero center frequency. The exact translational viscous square from b8cb8b5c belongs ONLY in its matched original allocation; no second use or debit against 3/4 D3. The remaining correlation is the actual signed spatial and even angular amplitude in the noncollinear active regime, including time derivative and actual moving boundary weights. The above transverse-center factor is not uniform smallness on critical scales; a summable unweighted bound from the already demonstrated finite energy/gradient prices still not established. R_rem open, do not rename a new inequality as closure.
