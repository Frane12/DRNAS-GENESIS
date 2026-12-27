
# Causal viscous response and unweighted closure: exact global W and owner interfaces
26 Dec 2026. Full smooth unforced 3D NS on R³, ν>0. Γ and W are relative gradient diagnostics; original critical full-h mixed-viscosity master remains distinct. Preserve matching original Q, old positive reserves and one 3/4 D3. The lower bounds below are physical costs, NOT newly spendable dissipations in that master.

## A. Exact coupled W creation, strain/rotation/transport cancellation
At two material endpoints use U,V, G_U,G_V, T=δG=G_U−G_V, Gbar=(G_U+G_V)/2. Let X=sym T,O=skew T, Gbar=Sbar+Ωbar, T_i=∂_{X,i}T, Gbar_i=∂_{X,i}Gbar, X_i=sym T_i,O_i=skew T_i. Common translation ∂_{X,i}=∂_{x,i}+∂_{y,i}, D₂=∂t+U·∇x+V·∇y, L₂=D₂−νΔ_X. Define F=−δ(G²)−δK, K=∇²p, −Δp=trG². Then L₂T=F, Γ=T:T/2, W=νΣ_i T_i:T_i/2, Vd=νΔ_XΓ−2W.
Exact transport commutator
 J_i=Σ_l [Gbar_(li) T_l+T_(li) Gbar_l],
 L₂T_i=∂_{X,i}F−J_i.
Here Gbar_(li),T_(li) are MATRIX COMPONENTS; Gbar_l,T_l with single subscript are common spatial derivatives. Since δ(G²)={Gbar,T}, {A,B}=AB+BA,
 ∂_{X,i}F=−{Gbar,T_i}−{Gbar_i,T}−δ∂_i K.
Therefore
 L₂W=−νΣ_i[T_i:{Gbar,T_i}+T_i:{Gbar_i,T}+T_i:δ∂_iK+T_i:J_i]−ν²|∇²_X T|².
Pressure trace drops exactly because tr T_i=0; T_i:δ∂K=X_i:tf(δ∂K).
Anticommutator with a skew matrix is skew-adjoint in Frobenius inner product. Thus mean rotation Ωbar cancels in T_i:{Gbar,T_i} exactly, and
 −T_i:{Gbar,T_i}=−2tr(Sbar X_i²)+2tr(Sbar O_i²).
The mixed mean-gradient term expands as
 T_i:{Gbar_i,T}
 =X_i:({Sbar_i,X}+{Ωbar_i,O})+O_i:({Sbar_i,O}+{Ωbar_i,X}).
Do not separately assert that these mixed rotation terms cancel or have a fixed sign. For the transport term,
 Σ_i T_i:J_i=Σ_(i,l) Sbar_(li)(T_i:T_l)+Σ_(i,l) T_(li)(T_i:Gbar_l).
The first Gram matrix is symmetric, so the skew part of mean Gbar cancels here exactly as well. The remaining transport coupling is signed. This provides a complete signed gradient-creation decomposition: actual ∂K, mean strain, mean gradient/rotation coupling, two transport terms, genuine viscosity −ν²|∇²T|². Positive input F:T alone does not determine ∇F:T_i. No assumption of later response.

For any smooth nonnegative actual coefficient μ(x,y,t)=χ_j(ρ)ρ^-3 θ_j(x,y,t), the pair divergence vanishes by div u=0:
 d/dt ∫∫μ W = ∫∫ μ L₂W + ∫∫(D₂μ+νΔ_Xμ)W.
Integrate any prefix [0,t] retaining BOTH W endpoints, all signed source integrals, viscosity, and complete owner flux. At fixed ρ kernel D₂ρ=(U−V)·n and ∇_Xρ=0, but θ_j generally changes with velocity, memory and time. Only Δ_X of radial kernel is zero. Exact independent viscosity decomposition
 ∫∫μ Vd=ν∫∫Γ Δ_Xμ−2∫∫μ W.
For sharp masks take justified smooth limits of the actual source/flux (no unproved interface regularity claimed). Overlapping intervals are never counted twice: use the same material history with terminal initial-state equality at adjoining endpoints. Finite prefix identities alone are not uniform bounds; the owner flux and endpoints may have no uniform control.

## B. A precise global Fourier bridge for W and Γ (unweighted, full annulus)
Let μ_r(z)=r^-3 φ(z/r), φ radial nonnegative smooth supported on α≤|z|≤β, α>0, m=∫φ>0. Full annulus means θ=1, no paid-mask inference. Adopt Plancherel convention with real Fourier multiplier μhat and μhat(0)=m. Define A=||Δu||₂²,Z=||∇u||₂²,E=||u||₂²/2. Then by translation and the exact nonnegative pair squares:
 E_r=1/2∫∫μ_r|δu|² = ∫ (m−μhat_r(k)) |û(k)|² dk,
 Γ_r=∫∫μ_rΓ = ∫ (m−μhat_r(k)) |k|²|û(k)|² dk,
 W_r=∫∫μ_r W = ν∫ (m−μhat_r(k)) |k|⁴|û(k)|² dk.
Here ∥∇²u∥₂²=A. No component orientation or phase dropped: these quadratic translation-integrated identities follow exactly from Plancherel. Angular average of e^{ik·z} is sinc(|k|ρ). For x≤1, 1−sinc x ≥ x²(1/6−1/120)=19x²/120 by alternating Taylor. For x≥1 and x≤π, sinc x decreases (sin x−x cos x derivative x sin x≥0); for x≥π, sinc x≤1/π. Thus
  (19/120)m min((αr|k|)²,1) ≤ m−μhat_r(k) ≤ 2m min((βr|k|)²,1).
Upper follows angular average 1−cos ≤ min(x²/2,2). Constants independent r,time,configuration. Hence W_r measures actual high-frequency palinstrophy at scale r: W_r≥(19/120)mν∫ min((αr|k|)²,1)|k|⁴|û|².
Cauchy in this SAME positive multiplier gives
 Γ_r² ≤ E_r W_r/ν,
 E_r≤4m E and E_r≤(mβ²/2)r² Z by translation. Consequently W_r≥ν Γ_r² / E_r (if E_r=0, Γ_r=W_r=0). This is a rigorous instantaneous lower cost of large relative-gradient storage integrated across the entire annulus. It does NOT force Γ_r or W_r to grow monotonically, or bound the positive source term; E_r depends on configuration. Does not allow new D3 spending.

In particular for r≥sqrt(2Z/A)/α, ∫_(|k|<(αr)^−1)|k|⁴|û|²≤ Z/(αr)²≤A/2. Therefore W_r≥(19/240)m ν A at every such instant. One can choose this moving diagnostic radius at each time without differentiating it in the inequality. On fixed physical outer support R0 this assertion applies only if that requirement fits; unrestricted diagnostic radius always exists. If differentiating r(t)=sqrt(2Z/A)/α, its actual A' and Z' boundary terms MUST be included; no uniform bound of those claimed.

## C. An unweighted necessary cumulative price of record growth, not a sufficient bound
Global energy E′=−νZ. Global enstrophy exact Z′=−2∫G:G²−2νA (integral pressure contraction vanishes by divergence-free). Full G tensor retained with signs. In the following only a necessary upper estimate for positive record growth is used:
 M(t)=max_{s≤t}Z(s), a.e. on M′>0, Z=M,Z′=M′. Sobolev interpolation ∥G∥₃≤C_S (ZA)^1/4 gives M′≤C (MA)^3/4. By Plancherel/Cauchy Z²≤2EA. Hence on records
 M′ ≤ C A (2E0)^1/4 M^1/4,
 A ≥ c E0^−1/4 M^−1/4 M′.
Combine with B at r(t)≥sqrt(2Z/A)/α:
 ∫₀ᵗ W_(r(s))(s) ds ≥ c m ν E0^−1/4 (M(t)^3/4−M0^3/4).
Constants fixed; exact record M AC on each smooth prefix, derivative zero off records, no monotonic Z assumed. All reactivations counted along one history. This physically excludes a growing global enstrophy record with bounded cumulative WHOLE-annulus W at that actual scale. But full ∫A is not known finite. Weighted clock ∫A/M² permits cost from record increases, since necessary integrand proportional to M^−9/4 M′ has finite integral even for M→∞. Thus this result is a necessary cost (unweighted), not the desired upper bound. No claim that all full-annulus W belongs to current owner or that pressure source is paid twice. Also no claim that A,νA or W is an independent available reserve in original mixed master.

## D. Exact owner bridge including interface and why simple transfer to original Hessian fails
Let d=δu, T=∇_X d and actual smooth θ∈[0,1] at a fixed time, μ=μ_r θ, define Γ_θ=1/2∫μ|T|², E_θ=1/2∫μ|d|², W_θ=ν/2∫μ|∇_X T|². Integration by parts in common X:
 2Γ_θ + I_θ=−∫ μ d·Δ_X d,
 I_θ=∫ μ_r d·(T ∇_X θ).
Using |Δ_X d|²≤3|∇_X T|² and Cauchy, exact lower estimate
 (2Γ_θ+I_θ)² ≤ (12/ν) E_θ W_θ.
This displays the actual signed interface transfer, not a new independent condition assumed finite. For θ=1 full Fourier bound in B is sharper. Arbitrary θ can have I_θ of either sign and may cancel 2Γ_θ. A mask's lower-bound receipts on different terms do not allow subtracting old W from whole W to obtain a lower bound for fresh W. Need actual ownership. No division by θ, no assumption of uniform mask derivatives.

Original full-h exterior Hessian on fresh matching Q has
 Hnet=G_mixed−Q/2=Σ_i [B_i^T A_m B_i+B_i^T X_m m_i+m_i^T M_m m_i],
 B_i=T e_i, m_i=Gbar e_i, A_m=S+(E_U−E_V)/4, X_m=D+E_U+E_V, M_m=E_U−E_V−D^TS^-1D/4,
 h(v)=|v|v,K_n=I/4+3nn^T,S=sym(K_n avg Dh),D=K_n(Dh_U−Dh_V), E_U/E_V the exact velocity Hessian contractions as in 768a517. Thus Γ is only relative-gradient part, W its gradient cost; both common-gradient blocks and velocity geometrical weights remain. No identity replacing Hnet by Γ or W.

Concrete exact local incompatibility of any pure local Γ,W transfer: choose aligned positive velocities U=e1,V=4e1, n=e2, endpoint gradient jets a=(1+ε)e1 and b=e1 in common x2 direction, all other directions zero, and second/third spatial derivatives zero (or matching differences). Recall aligned full-h G_mixed=k[(6r−2s)a²+(6s−2r)b²−4(r+s)ab] in scalar components, k=1/4. Here G_mixed=−6ε−ε²/2<0 for ε>0. Γ=ε²/2 and W=0. With ε=0, G_mixed=0 but Q/2>0 since D m≠0, so Hnet=−Q/2 is a genuine COERCIVITY-retention deficit but not itself negative original G. For ε>0, original G is strictly adverse while Γ→0 quadratically. Full-h source is not controlled by an instantaneous constant times Γ+W uniformly over such pairs. These trace-free affine jets with vanishing higher derivatives are realizable by compact smooth solenoidal vector potentials splicing disjoint balls (previous local realization proof b430faf). For a specific periodic shear reference with r=1,s=4 at x2=0,π, set even cosine coefficients c2=10/3,c4=−5/6; odd c1=−27/16,c3=3/16. Even sine coefficients d2=2A0/3,d4=−A0/12 with A0=(2+ε)/2; odd d1=9B0/8,d3=−B0/24 with B0=ε/2. Then exact values r,s, derivatives 1+ε,1, and f'',f''' both zero at endpoints. Curl-localize the bounded zero-mean shear on R³ as in CORE, retaining exact core spatial jets and full actual Poisson dynamics at initial datum. At π separation and R0=4, for large localization Z,A,E∼L³, Rν→0,Rfar→∞, old velocity/relative/low-speed/far selectors fail (w=2.5, β=1.2, CAP inactive, min fixed positive, Lp→0,T_hi→∞) and strict Hnet<0 rejects favorable and oriented selectors on this frozen admissible manifest. Whole group may still pay; no claim of global signed or same-history divergent witness. Pressure/temporal derivatives of localized shear are not set to zero.
This demonstrates the missing common-gradient/weight ownership bridge, not a proof of failure of cumulative dynamics. The full time interaction with pressure and W may still compensate.

## E. Exact unweighting, all record terms and boundary flux
Let for a fixed or record-moving radial annulus f=P_r+N_r and g_r=Γ_r. Write
 g_r′=f−ν L_r+B_r+C_r, with C_r=0 for fixed radius.
Set J(t)=∫₀ᵗ f(s)/M(s)² ds. On every smooth prefix AC record and integration by parts give
 ∫₀ᵗ f = M(t)² J(t) − ∫₀ᵗ J(s) d(M²(s))
          = M0² J(t)+∫₀ᵗ [J(t)−J(s)] d(M²(s)).
This is exact, retaining derivative of weight and cancellation of constant history. On each record block [t_i,t_(i+1)] same formula with J−J(t_i) and exact endpoint M. Blocks concatenate with original terminal terms; no reset of physical field or J. The prior uniform bound |J|≤C controls weighted action, NOT the Stieltjes integral with growing M². Future compensation is not available on an unfinished prefix. Indeed the exact local tail J(t)−J(s)=g_r(t)/M(t)²−g_r(s)/M(s)² +∫_s^t (νL_r−B_r−C_r)/M² +2∫_s^t g_r dM/M³. Substitution and Fubini cancel the record terms exactly and recover
 ∫₀ᵗ f = g_r(t)−g_r(0)+ν∫₀ᵗ L_r−∫₀ᵗ(B_r+C_r).
No unweighted source has disappeared; the terminal stock, actual L_r and transport/boundary remain. For evolving actual θ, this includes its true D₂θ and νΔ_Xθ contributions, not C_r alone. Normalized proof does not give bounded terminal g_r nor finite unweighted L_r. Summing per-record absolute estimates would lose telescoping and introduce factors M², impermissible. Keep original S_net≥Y; do not subtract Γ or W from it without an exact matching owner and coercivity audit.

## F. Status
New exact full-shell W/Γ Fourier relation, lower quadratic cost, record-growth cumulative W lower price, and owner-interface bridge are rigorous physical results. Full signed W-production law retains both rotation cancellations and actual mixed terms. These do not pay any new fraction of original 3/4D3. Generic remaining R_rem = still unallocated full-h signed middle-amplitude mixed block + unmatched components including bJ_other and U_actual_unmatched (prior original master), not Γ or W alone. Existing energy and normalized palinstrophy do not supply a uniform upper bound for these terms. No global regularity, no cumulative counterexample for one fixed datum.
