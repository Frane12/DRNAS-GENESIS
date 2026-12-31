# DRNAS — audit apsolutnog rekorda i zajednički lokalni helički Gram
31.12.2026. **GLOBAL REGULARITY — OPEN.** Independent mathematical review of Frane's supplied HTML `DRNAS_apsolutni_rekord.html`, especially §§4–8, and a new exact bridge to the already committed [high-self Gram](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md). The new local Gram test can be intersected with the supplied §8 same-front, same-component geometric gates, without spending another term of diffusion. No numerical replay performed for this NEW local Gram diagnostic yet. ¾D₃ untouched.

## 1. Independent audit of the supplied joint lemma
The important advance in the HTML is the passage from distinct necessary sets to the SAME times of the advancing record. For the actual complete first-hit interval I_j and F={Z=R,Y>0},
    ∫_(I_j∩F)Y=R_j,     ∫_(I_j∩F^c)Y=0.
Reason: dR=1_F Y dt a.e. for the running maximum of smooth Z; no plateau or return atom. By the independently verified CORE estimate |Y−Q(v_j)|≤C R_j Z, the SIGNED off-front integral of Q(v_j)/R_j is bounded in absolute value by C m_j, m_j=∫I_j Z. This is not a bound on ∫_(F^c)|Q|. On F the Y sign is positive, so each discarded self gate with Q_+≤C R_j Z gives a paid missing increment of the record, whereas Q<0 inside the retained set must remain.

Checked the principal estimates of the HTML's §§4–8:
- Biot–Savart full stretching kernel: differentiating ω(y)×r/|r|³, the first antisymmetric term contracts to zero; the radial derivative yields +3/(4π) f(x)² f(y) g(x,y)/|r|³ with the stated g. The contact isotropic term cancels, and replacing ω(y) by ω(y)−ω(x) removes the diagonal singularity in the absolute estimate. For the smooth finite prefixes assumed, translation L² bound ≤|r|√A and f L⁴ bound give near-pair cost C l Z^(1/4) A^(5/4), exactly compatible with A≤C Z³/ν⁴ on the FULL positive record front. Far cost C Z^(3/2)b^(−3/2), weak endpoint C τ Z log(b/l), weak angle HLS I_(1/2):L²→L³ and ||f||₃²≤C√(ZA) give the stated C ZΛ. Same estimates on receiver-truncated vorticity use f(f−Λ)_+≤f². The pair split is global raw stretching, not an individual projected spatial source.
- On actual high v, remove componentwise translation, skew rigid motion and gradient in the truncated vorticity variable z. Integration by parts with div ω_v=0 and zero trace of z ensures these do not contribute to P_z; skew contribution vanishes since z∥ω_v. The exact square with ∇z+(v−b)⊗ω_v/(2ν) has the correct sign and both viscosity pieces sum to the original one. At thresholds use the lower positive-part function g₀=(f−Λ/2)_+ and the zero extension of its positivity component (approximate by higher truncations). Do not extend 1_G f as H¹ by assertion.
- The HTML §8.2 ratio p₀=f(f−Λ)_+/g₀² lies in [0,1] because for f>Λ the denominator minus numerator is Λ²/4. Local Neumann Rayleigh test of 1_Gg₀ in each cube is legitimate with no artificial Dirichlet cell wall; original dissipation dominates both truncated amplitude gradient and angular gradient. Cheap cubes collectively contribute at most ΛΣ∫g₀²≤2Λ Z. The local Rayleigh bound is only an upper, so negative cheap-cube work goes into the actual nonnegative penalty N_j, not zero.
- For the remaining same-front Θ_j and the actual T_j,N_j of HTML §8.3, the pointwise absolute error ≤C R_j Z proves (18) by integrating entire record fronts. It proves (19) by direct comparison on F with its TRUE weight B=R(1+ρ)≥R_j, and does NOT follow from simply changing denominators in (18). All signed negative terms are retained at the same times. The condition c<1 (or divergent nonnegative record deficits) is strict; O(log) alone is not enough.
- The HTML §7 coefficient bridge is exact: (log A_c)'=R_exact/μ−(3/2)ρ′ on the active set, followed by the clipped chain rule with initial L_c=0. The omitted record measure is bounded using μ/Z≤h₀ on F outside activity and E′=−2νZ. R_fresh−R_exact still needs the old one-sided integrated estimate. No new equivalence to the self Q is claimed.

Verdict: these main analytical identities and signs withstand this independent line-by-line check under their stated smoothness, integrability, and actual partition assumptions. The supplied numerical tables were read, not rerun here. They properly retain spatial FAIL and distinguish the late TG local high revival from GLOBAL Z records. The enormous remaining work is the signed upper for T_j−N_j on a sequence of the same Θ_j, not a proof of universal local braking.

## 2. NEW exact local two-neutrality fit, no need to assume local Fourier support
On each fixed I_j take the SAME actual v=P_>u, ω=curl v, L=−Δ, global U=||v||²,G=||ω||²,A=||Lv||². Let W=v×ω, F_v=ΠW=W−∇π_v (self Bernoulli pressure of the diagnostic v, not the actual whole-fluid pressure, which remains in the full v equation).
For any existing simultaneous nonnegative material/spatial partition χ_i≥0, Σχ_i=1, put weighted real Hilbert inner product 〈a,b〉_i=∫χ_i a·b. Fit spatially constant (time-dependent allowed) coefficients within each zone:
    r_i=Lv−a_i v−b_i ω,     d_i²=min_(a_i,b_i)||r_i||_i²,
    e_i²=min_(c_i)||ω−c_i v||_i².
Use Moore–Penrose projection on singular/zero local Grams, no division by zero. The pointwise identity W·v=W·ω=0 gives, **before any spatial integration by parts**,
    P(v)=〈Lv,F_v〉=∫Lv·W=Σ_i∫χ_i r_i·W.              (1)
Also W=v×(ω−c_i v) pointwise in every zone. No marker gradients needed in (1), so it extends to any measurable finite/countable partition where sums converge. It is not a new local enstrophy derivative or assertion that a zone is an autonomous NS system. The cancellation concerns the entire HHH self term.

The full projected-force version preserves the missing pressure interface. For smooth χ_i, using global 〈Lv,∇π_v〉=0 and div v=div ω=0,
    P=Σ_i〈χ_i r_i,F_v〉
         +Σ_i∫π_v(a_i v+b_i ω)·∇χ_i.                (2)
A common (a,b) makes the second sum vanish. It is gauge independent, since integral of (a_i v+b_i ω)·∇χ_i=0. Relative coefficient differences in the actual partitions matter; one cannot keep the local computed projected work and delete (2)'s interface. For countably many rough labels use (1) directly; (2) requires justified interface sums. All actual pressure in the full evolution remains.

### Exact LOCAL Gram moments: do not confuse gradient and curl densities
Set U_i=〈v,v〉_i, W_i=〈ω,ω〉_i, A_i=〈Lv,Lv〉_i, C_i=〈v,ω〉_i, H_i=〈v,Lv〉_i, J_i=〈ω,Lv〉_i. In a spatial zone H_i is NOT automatically ||∇v||_i² or W_i; the equality uses GLOBAL integration by parts. Form actual weighted Gram
    M_i=[[U_i,C_i,H_i],[C_i,W_i,J_i],[H_i,J_i,A_i]].
For U_i>0 and U_i W_i−C_i²>0,
    e_i²=W_i−C_i²/U_i,
    d_i²=A_i−H_i²/U_i−(J_i−C_i H_i/U_i)²/(W_i−C_i²/U_i).
Thus d_i² e_i²=det(M_i)/U_i. If local two-by-two Gram degenerates, use Hilbert projection; for U_i>0, e_i=0 and the determinant and product are zero. If U_i=0, W=v×ω zero on that weighted support, so set its production upper contribution to zero. No claim a local Gram has a signed-curl Fourier measure; χ_i multiplication destroys local spectral orthogonality.

Define actual normalized local angular coefficients
    γ_i=〈χ_i r_i,W〉/[d_i ||W||_i] ∈[−1,1]
when nonzero denominator, else 0 and zero actual pairing. Put
    ζ_χ = [Σ_i (γ_i)_+ d_i e_i]/√(A G),
zero when global A G=0. One ordinary global Cauchy gives
    Σ d_i²≤D_H²,  Σ e_i²≤a₀²G,
    0≤ζ_χ≤(Σ d_i²/A)^(1/2)(Σ e_i²/G)^(1/2)≤β a₀.
There is no zone-count factor. Compare with the global projected-force orientation κ=γ_+βa₀: ζ_χ need NOT be numerically below κ, because its raw angular factors differ. Both are valid upper tests of the SAME P, so use their minimum, never their sum as an additional dissipation.

Indeed (1) gives
    P ≤Σ (γ_i)_+ d_i ||W||_i
      ≤||v||∞ Σ (γ_i)_+ d_i e_i
      ≤C_A ζ_χ G^(3/4) A^(3/4).
The same global Agmon inequality as in HIGH-SELF applies to the actual high field. With κ_eff=min(κ,ζ_χ) and the ORIGINAL full viscous loss νA, optimization yields
    Q_+ ≤(27 C_A^4/256)ν^(−3) κ_eff⁴ G³.             (3)
This is a genuine stronger analytic gate. Broad GLOBAL signed-curl width may be made by different zones with individually narrow local two-neutrality fits; such heterogeneity does not automatically produce self work. If the joint local determinants/actual orientation make ζ_χ small, (3) pays that part without a new reserve. Choosing refined labels is merely a more flexible test; coefficients need not be transported independently, and raw pairing prevents deleting physical work. At individual points with v×ω≠0 the best span{v,ω} residual is exactly |Lv·(v×ω)|/|v×ω|, explicitly showing which geometry cannot be fitted away. At zeros the actual pairing is zero.

## 3. Combine this gate with the SAME advancing-front geometric test from the HTML
On I_j, G≤4R_j. At times ζ_χ≤Λ R_j^(−1/4) (Λ fixed), (3) gives Q_+/R_j≤C_Λ Z. Hence their sum over disjoint record intervals is finite from ordinary energy. This applies to measurable actual labels and all returns. On the true front also Y≤Q_++C R_j Z by CORE, so their lost advancing-record work is bounded by the same C R_j Z. No sign assumed for Q off the front.

Take the original supplied HTML's Θ_j (already simultaneously F, κ, local concentration) and define
    Θ_j^new=Θ_j ∩ {ζ_χ>ΛR_j^(−1/4)}.
Use the EXACT same T_j,N_j from supplied §8.3, with their disjoint cell/region viscous bookkeeping, on the more selective time set. Since |Y−(T_j−N_j)|≤C R_j Z on Θ_j and Y>0 there, on the removed part Θ_j\Θ_j^new even the absolute value of T_j−N_j is ≤C R_j Z. It follows directly from (18) that
    Σ_(j<n) |1−(1/R_j)∫_(Θ_j^new)(T_j−N_j)dt|
           ≤ C_data,Λ [E(a)−E(t_n)]/(2ν).             (4)
The continuous log bound (19) remains true with this smaller Θ by direct pointwise comparison on the front and weight R(1+ρ)≥R_j. Same signed negative terms in the retained set. Note the fits (1) are used only to *discard a paid set of physical times*, not to subtract a new spatial dissipation from T_j. This avoids counting the viscosity spent in (3) twice.

Thus a putative singular fluid must repeatedly satisfy **all at once**:
- prior high global helical Gram and true force direction;
- local high velocity concentration, derivative Beltrami defect;
- sufficiently large true local weighted Gram/relative direction ζ_χ for the chosen actual partition;
- the supplied same-time geometric strong pairs and uncanceled negative cell/component work.

This gate is a necessary class. We have not proved that its recurrent actual intersection is empty.

## 4. A quantitative next test on the existing local Rayleigh cells
Use the supplied HTML's bad-component/high-Rayleigh cells (G,Q), with m_(GQ)=∫_(G∩Q)g₀² and λ_Q^#>Λ_j. Since T_(GQ)≤λ_Q^# m_(GQ), N_j≥0, the retained net work divided by R_j is ≤Σ m_(GQ)λ_Q^#/R_j. Put ℳ_j(t)=Σ_(G,Q retained)m_(GQ)≤2Z, and let w_j=log2/(1+j log2) on J≤j<2J. By (4), the weighted block net is log2+o(1). The ONE Cauchy bound is
    log2+o(1)
      ≤ (Σ_(block)∫_(Θ_j^new)ℳ_j)^(1/2)
          (Σ_(block) w_j² ∫_(Θ_j^new) Σ_(G,Q) m_(GQ)(λ_Q^#/R_j)²)^(1/2).
Consequently the weighted local Rayleigh second moment must diverge at least as reciprocal of the actual selected high mass-time. That mass-time≤2∫_(t_J,t_2J)Z→0, and may be much smaller after the joint filters. If it vanishes on a whole late block, (4) already fails. If the local Rayleigh moment were uniformly bounded along an unbounded block subsequence, contradiction. No uniform bound proved; high λ_Q alone does not determine actual net because its alignment defect and N_j remain. This is the space-resolved counterpart of the prior global helical block price, not another charged budget.

**STATUS:** mathematical audit of core §8 signed intersection is favorable under its hypotheses; new local Gram gate (1)–(4) proved from full high self contraction without forcing or new reserves. OPEN: rule out persistence of the same cumulative joint sector/relative motion, including migration of components and zones. No numerical PASS for new ζ_χ, no global proof. ¾D₃ netaknuto.
