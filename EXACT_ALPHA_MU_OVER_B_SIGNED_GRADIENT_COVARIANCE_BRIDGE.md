# Exact original signed alpha bridge through the uncentered gradient–covariance response

**DOKAZANO:** an exact full source matching with cancellation of the complete mixed gradient source, constant-centered pressure/deformation and higher-curvature pieces, plus an actual negative quadratic normalization response. **OTVORENO:** the remaining transformed pressure/stretching/viscous/activation complement and uniform coercive endpoints. This is directly in original I_b source, not a proof of regularity or a replacement assertion.

## Notation and original signed alpha law (distinct threshold and logarithm)

Use raw U=||u||²,Z=||ω||²,A=||∇ω||²,P=∫ω·q, q=Sω, Y=P−νA,k=Y/Z,p=P/Z,m=A/Z,c=Z/U. Exact U′=−2νZ, Z′=2Y. On smooth nonzero history define
\[
 s=\log(U(0)/U),\quad s'=2νc,\quad \chi=UY/(\nu Z²).
\]
Let \(\ell_{\rm thr}(s)\ge1\) be the original locally AC activation threshold; use ξ=(χ−ℓ_thr)/χ when χ>ℓ_thr and zero otherwise (no division by χ off mask). This threshold is **not** density log b used below. On positive active mask α=ZY′/(2Y²). Exact original signed alpha integral, in s:
\[
 I_{\mathrm{thr},s}=(\chi-\ell_{\rm thr})_+\chi(\alpha-2)
 =\xi(\chi_s+\chi).
\]
Physical time, even without α division:
\[
 \dot I_{\rm thr}=\xi \frac{U}{\nu Z²}(Y'-4Y²/Z)
 =\mu\left(\int\mathcal T-4k²\right),\quad \mu=\xi U/(\nu Z).
\]
Indeed normalized physical source \(\mathcal L f=\mathcal T−2kf\) with f=(ω·q−ν|∇ω|²)/Z, ∫f=k, so k′=∫T−2k² and Y′/Z=∫T. This is the original signed source, not its absolute value or unrelated TV.

## Full covariance source and matching algebra

Use fixed ε>0 and physical density
\[
 ρ=|ω|²/Z,\ j=ω·q/Z,\ d=|\nablaω|²/Z,\ h=j-kρ,\ g=h-\nu d,\quad
 r=ρ+\epsilon,\ v=\log r,\ b=\log(1+ρ/\epsilon),\ B=\intρb,\ W=b-B.
\]
Let C=∫bg,I=∫r|∇v|²,J=C+νI/2,K=J+2ν∫bd. B>0 for nonzero Z but no uniform positive lower bound assumed. Verified actual identities from c503d7192a04246c8dbb1643ea4e167241828971:
\[
\begin{split}
 \mathcal T={}&Z^{-1}(|q|²-\omega·\mathrm{div}F-4ν\nablaω:\nabla q
 +2ν\nablaω:(\nablaω A_{\rm mat})+2ν²|\nabla²ω|²),\\
 K'={}&Z^{-1}\int W (|q|²-\omega·\mathrm{div}F)
   +4ν B Z^{-1}\int\nablaω:\nabla q\\
 &-2ν Z^{-1}\int(b+B)\nablaω:(\nablaω A_{\rm mat})
   -4k\int b h-\nu\int r\nabla v·S\nabla v
   +2\int h²/r\\
 &+\nu²\int[-2(b+B)|\nabla²(\omega/\sqrt Z)|²-r|\nabla²v|²
     -4\nabla v·\nabla d+2d|\nabla v|²-2d²/r].
\end{split}
\]
F=∇p_pressure⊗ω+2νΣ∂_lu⊗∂_lω, A_mat=∇u, material NS \(\mathcal Lq=−\mathrm{div}F\). All transport cancellations use actual domain integrals, not a localized approximation.

Set a0=U/(ν Z B), a=ξ a0=μ/B. On each regular prefix this is finite AC (B positive continuous, U,Z positive; no future uniform bounds). Then:
* Pressure/q² coefficient μ+aW=a b.
* ∇ω:∇q coefficient −4νμ+4νaB=0 **exactly**.
* deformation coefficient 2νμ−2νa(b+B)=−2νa b.
* higher Hess coefficient 2ν²μ−2ν²a(b+B)=−2ν²a b.
* mean drift −4μk²−4ak∫bh=−4ak∫bj exactly, since h=j−kρ and μ=aB.

Consequently
\[
 \dot I_{\rm thr}+aK'=a\mathcal R_b
\]
where the actual signed transformed source is
\[
\begin{split}
 \mathcal R_b={}&
 Z^{-1}\int b (|q|²-\omega·\mathrm{div}F-2ν\nablaω:(\nablaω A_{\rm mat}))
 -4k\int b j+2\int h²/r-\nu\int r\nabla v·S\nabla v\\
 &+\nu²\int\mathcal V_b,\\
 \mathcal V_b={}&-2b|\nabla²(\omega/\sqrt Z)|²-r|\nabla²v|²
       -4\nabla v·\nabla d+2d|\nabla v|²-2d²/r.
\end{split}
\]
All terms off active mask a=0, I_dot=0; no resetting K history. Only b-weighted negative Hess block remains: the **B part of previous (b+B) negative square has been used once in matching original alpha positive higher viscosity source**. Do not retain it separately, or reuse the earlier b+B selector as if unchanged. Full rank-one completion in c503d... applies with β replaced by b on b>0; on zeros b=0 retain polynomial block or limiting exact formula (no uniform division by b). This gives a real favorable geometry selector for transformed coupled viscosity block only. Other pressure, q², h² and signed deformation terms not yet paid.

## Actual moving activation and endpoint return

Physical derivative of storage aK must be retained:
\[
 (I_{\rm thr}+aK)'=a\mathcal R_b+a'K,\quad
 a'K=a0 K ξ'+aK[-2νc-2k-B'/B].
\]
On χ>ℓ_thr,
\[
 ξ'=(\ell_{\rm thr}\chi')/\chi²-(\ell_{\rm thr}'(s)s')/\chi,
\]
off mask use zero a.e., no division by ξ. The full ξ extension is locally AC and vanishes at threshold; all boundary contacts retained by chain rule through arbitrary number of episodes including incomplete last episode. The a0 may depend strongly on B; B>0 on regular prefix does not imply uniform lower bound near maximal time. If ε fixed and Z>0, ∫ρ b>0 because ρ is probability and not zero a.e.; this only establishes pointwise positivity.

Exact B′ from \(\mathcal Lρ=2g\), density b'=1/r:
\[
 B'=2\int g(b+ρ/r)-ν\int (2/r-ρ/r²)|\nablaρ|²
 =2C+2\int gρ/r-\nu I-\nu\epsilon I_0,\quad I_0=\int|\nablaρ|²/r².
\]
Since K=C+νI/2+2νD_b, D_b=∫bd,
\[
 B'=2K+L_B,\quad
 L_B=-2νI-4νD_b+2\int gρ/r-\nu\epsilon I_0 .
\]
Thus a'K contains a **genuine negative normalization response**
\[
 -\frac aB K B'=-\frac{2a}B K²-\frac aB K L_B .
\]
It is not a new physical dissipation, comes from actual divisor B and its signed evolution. Retain mixed return. Exact square
\[
 -2K²-K L_B=-2(K+L_B/4)^2+L_B²/8
\]
or if reserving one K², −2K²−K L_B=−K²−(K+L_B/2)^2+L_B²/4. The residual L_B²/B is not known to be controlled by already finite budgets: D_b, I and signed ∫gρ/r are actual. Cauchy |∫gρ/r|²≤∫g²/r (since ∫ρ²/r≤1) does not pay positive g². D_b² can be estimated via (∫b²r)(∫d²/r) but ratio ∫b²r/B has no proved uniform bound, so no automatic absorption by negative d²/r in V_b.

A genuine favorable sub-sector for only this normalization return is −K L_B≤(2−η)K², yielding response ≤−η a K²/B, η≥0. This is an exact selector on actual quantities, not asserted globally or presented as a theorem guaranteeing residence; adverse cases retained.

One may combine drift terms exactly if useful:
\[
 -4ak\int bj-2a(\nu c+k)K =
 -a(2νc+6k)K+4akνD_b+2akνI-4ak²B,
\]
since ∫bj=K−νD_b−νI/2+kB. No sign assumed for K or covariance. On k>0,K≥0, K≥νD_b+νI/2 (equiv ∫bh≥0), the unexpanded −4ak∫bj−2a(νc+k)K is favorable, preserving actual signed term −4ak²B. Does not cover arbitrary trajectories.

Crucial activation return a0K ξ′ includes χ′ coefficient a0K ℓ_thr/χ². Relative to original ξχ′, this can be singular near ξ=0; identity never divides by ξ, and there is no proved universal cancellation. Endpoint K≥J (added nonnegative D_b) but K may be negative. Exact decomposition
K=νm B+νD_b+νI/2+∫W(j−pρ) gives K_-≤√(V_S/Z)√Var_ρ(b), V_S=||q−pω||₂². Thus neither aK nor its endpoint uniform coercivity established, especially near B→0 or record growth. This prevents claiming a signed uniform upper bound for I_thr from storage identity alone.

## Optional partial smooth transfer, not full closure

To avoid a return singularity one may choose bounded increasing Φ with 0≤Φ′≤1, |Φ|≤1 and storage G=κ ξ² Φ(X), X=a0K. Then G′ contains a_part K′ with a_part=κ ξ² a0 Φ′ and transfers fraction θ=a_part B/μ=κ ξ Φ′ when μ>0. Exact
\[
 \dot I_{\rm thr}+a_{\rm part}K'=(1-\theta)\dot I_{\rm thr}+a_{\rm part}\mathcal R_b.
\]
Remaining G′ terms =2κ ξξ′Φ(X)+κ ξ² Φ′(X)X a0′/a0. Return proportional ξχ′ has coefficient 2κΦ(X)ℓ_thr/χ² of magnitude≤2κ; moving threshold term retained separately. Bounded storage endpoint |G|≤κ. However no positive uniform lower θ, no bound of adverse X-normalization return or true remaining source, so not a solution. It only trades a potentially singular full activation return for an exact finite return on a partial actual source share.

## First unclosed analytic obligation

Full original alpha source is now exactly linked to positive logarithm geometry and new nonlinear B response. Remaining pressure/nonlinear b-weighted production, mixed viscous selector complement, activation and endpoints must be controlled simultaneously along one fixed fluid. Pressure can be integrated by parts exactly −∫b ω·divF/Z=∫(b∇ω+ω⊗∇b):F/Z, but no sign or existing uniform critical budget for joint contraction is established. All F1 and centering contributions remain in the signed original history even when almost canceled; small net observation is not permission to set them to zero. No numerical sign or finite-prefix variation bound resolves complement. No extra J_E/A, ¾D3, no doubling of B negative square, no assumed self-brake.
