# Independent dimensionless mu/B original signed alpha bridge audit

Audits b029bac77ae53d74a34c2a73fb878719c9ba6b2d and parent dd4d80d59587d4d1ba292f40a67fc47e876f790b. **DOKAZANO** exact matching and quadratic normalization/mean partition; **OTVORENO** actual cumulative adverse pressure/gradient, activation and endpoints.

## Exact physical source before dimensional normalization

Same raw U=||u||²,Z=||ω||²,A=||∇ω||²,P=∫ω·q, q=Sω, Y=P−νA,k=Y/Z,p=P/Z,m=A/Z,c=Z/U, s=log(U0/U), ds/dt=2νc, χ=k/(νc). Fixed ε>0, ρ=|ω|²/Z, j=ω·q/Z,d=|∇ω|²/Z, f=j−νd, h=j−kρ,g=h−νd=f−kρ, r=ρ+ε, b=log(r/ε), B=∫ρb, W=b−B, C=∫bg,I=∫r|∇b|²,D_b=∫bd,J=C+νI/2,K=J+2νD_b. Here K is the density-covariance storage, not the spectral ratio K_rec.

On every smooth compact regular prefix with nonzero U,Z, all quantities here are finite under the regularity needed for the displayed derivatives. In particular ρ∈L¹∩L∞, B∈(0,∞) since ρ integrates to one and 0≤ρb≤ρ²/ε. B continuous and pointwise positive gives a local compact-prefix lower bound, but not a uniform terminal one. The constant ε contributes no infinite-volume integral: I=∫|∇ρ|²/(ρ+ε)≤4A/Z, and I0=∫|∇ρ|²/(ρ+ε)²≤I/ε. Integrability of b and its derivative follows from these same regulated identities and smooth fields. All global integrations can be justified by spatial cutoff on such prefixes; no limit at a hypothetical terminal maximal time has been exchanged with a derivative.

Writing ℒ=∂t+u·∇−νΔ, the prior true q equation ℒq=−div F and normalized vorticity equations give
  ℒρ=2g, ℒf=T−2kf, k'=∫T−2k²,
  ℒg=T−ρ∫T−4kg.
The material gradient gives
  ℒd=2∇ω:∇q/Z−2∇ω:(∇ω∇u)/Z−2ν|∇²ω|²/Z−2kd.
Also ℒb=2g/r+ν|∇b|². The product chain and exact density Fisher differentiation yield
  C'=∫W T−4kC+2∫g²/r+ν∫g|∇b|²−2ν∫∇b·∇g,
  I'=-2∫r ∇b·S∇b−2ν∫r|∇²b|²+4∫∇b·∇g−2∫g|∇b|².
Thus J'=∫WT−4kC+2∫g²/r−ν∫r∇b·S∇b−ν²∫r|∇²b|², exactly. Further
  D_b'=∫b ℒd+2∫dg/r+ν∫d|∇b|²−2ν∫∇b·∇d.
Combining K'=J'+2νD_b' gives pressure/q² coefficient W, gradient mixed coefficient 4ν B, deformation coefficient −2ν(b+B), curvature coefficient −2ν²(b+B), mean −4k(C+νD_b)=−4k∫bh, and 2g²/r+4νdg/r=2h²/r−2ν²d²/r. This reproduces the full parent K' law, with Fisher and all remaining regulated terms included. The original source T itself follows from ℒj=(|q|²−ω·div F−2ν∇ω:∇q)/Z−2kj and the displayed ℒd, so no additional gradient term is hidden.

Let ℓ≥1 locally AC in s, ξ=(χ−ℓ)/χ when χ>ℓ and zero otherwise. Never use (1−ℓ/χ)_+ on negative χ. On active χ, α=ZY'/(2Y²) and χ_s=χ[(α−2)χ−1]. Therefore I_thr,s=(χ−ℓ)_+χ(α−2)=ξ(χ_s+χ), and in physical time dot I_thr=μ(∫T−4k²), μ=ξ/(νc). All quotients involving χ are restricted to active χ>ℓ≥1. Put a0=1/(νcB), a=ξa0. Since μ=aB, mixed ∇ω:∇q cancels exactly, pressure/q² gets b, deformation and curvature retain precisely −b rather than −(b+B), and mean becomes −4ak∫bj. Hence dot I_thr+aK'=a R_b with the archived complete R_b. The B share of old curvature was used once here and cannot be retained or spent elsewhere.

## Dimensionless bridge and true mean sign

The exact B' follows from f_density(ρ)=ρlog(1+ρ/ε), f_density'=b+ρ/r, f_density''=2/r−ρ/r²=1/r+ε/r²:
  B'=2C+2∫gρ/r−νI−νεI0=2K+L_B,
  L_B=−2νI−4νD_b+2∫gρ/r−νεI0.
Let X=a0K, L_*=L_B/(2νcB), D_*=(D_b+I/2)/(cB)≥0. Exact normalized divisor laws:
  (log B)_s=X+L_*,
  (log a0)_s=−1−χ−X−L_*,
  X_s=a0 K'/(2νc)−(1+χ)X−X²−L_*X.
Combining with the original source matching yields
  (I_thr+ξX)_s=ξ a0 R_b/(2νc)−ξ(1+χ)X−ξX²−ξL_*X+ξ_sX.
No new physical dissipation comes from −ξX²: it is the divisor's actual quadratic response, with mixed return intact. Indeed −ξX²+(ξ_s−ξL_*)X=B X(ξ/B)_s exactly. This uses B>0 locally; never uniform lower B.

K=∫bh+νD_b+νI/2, ∫bj=K−νD_b−νI/2+kB. Thus the original mean term −4k∫bj, multiplied by a0/(2νc), equals −2χ(X+χ−D_*). The full mean/normalization/activation block is exactly
  M=−ξX²−ξ(1+3χ)X−2ξχ²+2ξχD_*+C_s X,
  C_s=ξ_s−ξL_*.
On X≥D_*≥0 and C_sX≤(1−τ)ξ X², 0≤τ≤1, χ>ℓ, one obtains M≤−τξX²−ξ(1+χ)X−2ξχ². All retained terms favorable; use at most (1−τ) of the same quadratic term for return, never again outside this owner. The exact complementary square with C=ξ_s−ξ(1+3χ+L_*) is
  M=−τξX²−(1−τ)ξ[X−C/(2(1−τ)ξ)]²+C²/[4(1−τ)ξ]−2ξχ(χ−D_*).
This divided representation only holds ξ>0,τ<1; polynomial M valid at contact, no inferred finite integral of C²/ξ. Complement may itself be favorable; do not discard cross-sign compensation.

## Actual strict adverse covariance

X−D_*=∫bh/(ν c B); since p−k=νm,
  ∫bh=νmB+∫W(j−pρ).
Set V_S=||q−pω||², ζ=U²V_S/(2ν²Z³), Var_ρ(b)=∫ρ(b−B)². Actual weighted Cauchy gives
 |∫W(j−pρ)|≤√(V_S/Z)√Var_ρ(b)=νc√(2ζ Var_ρ(b)).
Therefore strict X<D_* requires 2ζ Var_ρ(b)>(m/c)²B². Also since X=D_*+m/c+cov/(νcB), X_-≤√(2ζ Var_ρ(b))/B. This bound does not give a terminal endpoint lower bound for ξX. In particular positive B pointwise or even small ξ does not bound this ratio generally. No independent sign assumption on the mean omitted.

## Near threshold and boundary scope

For ℓ<u, δ=u−ℓ>0, H=G_ℓ(clamp(χ,ℓ,u)) with G_ℓ(x)=x−ℓ−ℓlog(x/ℓ) for x>ℓ else zero, joint locally AC chain gives
 H_s=1_{ℓ<χ<u}ξχ_s+1_{χ≥u}ξ(u)u_s−ℓ_s log(clamp(χ,ℓ,u)/ℓ).
On χ=u use upper owner since χ_s=u_s a.e. on level coincidence; at χ=ℓ coefficient zero. Thus integrate near I_thr,s (not an absolute source) to obtain the archived upper bound sup δ²/(2ℓ)+∫δ ds+∫ (δ/ℓ)(|ℓ_s|+|u_s|) ds. If ℓ,u only BV rather than locally AC, supplement the chain by singular-continuous Stieltjes terms and exact jumps ΔH computed at fixed continuous χ. Along a straight segment of threshold jump (ℓ,u) with 1≤ℓ<u, the partial derivatives have absolute values ≤sup δ/ℓ (continuously through clamp contact). Therefore |ΔH|≤sup_segment(δ/ℓ)(|Δℓ|+|Δu|), and bounded thresholds of finite BV give a finite boundary cost. The unmodified derivative formula cannot silently be integrated across BV jumps. Likewise clipping or restricting the full μ/B bridge requires masked ξX boundary transfers; near owner's source must be debited once, not credited again.

If U*>0, s terminal finite but no automatic bound of ξX, ξ_s or C²/ξ. If U→0, s may diverge; for admissible bounded BV integrable f>0, ℓ=1+f,u=1+2f, near owner cost finite, but active deep ξ≥f/(1+2f) may decay. No uniform B lower, no uniform endpoint lower, no proof of actual cumulatively signed pressure/stretching/activation complement. The obstruction of a two-variable matching potential is exact: F_X=ξ implies F=ξ X+G(χ,ℓ), so universal cancellation of ξ_χ X by G alone for arbitrary X is impossible. This does not rule out a true additional NS correlation.

All exact local identities and algebra pass. No new J_E/A, no new ¾D3 debit, no regularity verdict beyond OPEN.
