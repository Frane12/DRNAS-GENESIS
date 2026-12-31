# DRNAS — PRIORITET 1: samostalna visoka proizvodnja na rekordima, helički Gram i prostorna cijena
31.12.2026. **GLOBAL REGULARITY — OPEN.** Same full unforced R³ NS evolution. Independent CORE audit of the requested cutoff theorem; GENESIS narrows the surviving regime by simultaneous signed-curl spectral spread, true force alignment, local concentration and ordinary-energy-time cost. Links [MID-ZONE-ABSOLUTE](MIDDLE_CORE_ABSOLUTE_GROWTH_RECORD_ZONE_HANDOFF.md), [MID-MM-CYCLE](MIDDLE_CORE_MM_CYCLE_WIDTH_AND_RECORD_PRICE.md). No extra reserve; protected ¾D₃ untouched. All fallbacks and signed returns retained. Numerical replay in a separate NEMESIS report.

## 1. CORE independent PASS: exact low-containing work bound
Take E=||u||₂²/2, Z=||∇u||₂²/2, L=−Δ, ν>0. If Z₀=0, finite-energy solenoidal u₀ is zero. Otherwise t_j are the genuine first hits of R_j=2^j Z₀, I_j=[t_j,t_(j+1)], so Z≤2R_j on I_j, but no lower bound during returns. Freeze K_j=K₀2^(2j/5)>0 on each interval, l=P_{≤K_j}u, v=P_{>K_j}u. For any one time define U=||u||₂, G=||∇u||₂². All projections are orthogonal R³ Fourier masks.

Let T(a,b,c)=−Σ_{i,k,m}∫ (∂_k a_i)(∂_i b_m)(∂_k c_m). For solenoidal w, full integration by parts gives T(w,w,w)=〈Lw,−Π(w·∇w)〉=∫ω_w·S_wω_w. Telescoping exactly,
    T(u,u,u)−T(v,v,v)=T(l,u,u)+T(v,l,u)+T(v,v,l).
This includes every low-containing ordered position exactly once (not just one high receiver). Each contraction ≤||∇l||_(∞,F) G. Unitary Fourier Cauchy with Frobenius gradient norm gives
    ||∇l||_(∞,F) ≤ (2π)^(-3/2) (4π K^5/5)^(1/2)||u||₂
                 = c₀ U K^(5/2),  c₀=1/(π√10).
Orthogonality gives ||Δu||₂²−||Δv||₂²=||Δl||₂²≤K²G. Therefore with
    Q(v)=T(v,v,v)−ν||Lv||₂²,
    |Z′−Q(v)| ≤ [6c₀√(2E₀)K^(5/2)+2νK²]Z.          (1)
Pressure drops only in these GLOBAL solenoidal contractions: the actual full equation, pressure and trajectory are unchanged. Q(v) is NOT the derivative of high storage.

Put m_j=∫_(I_j) Z dt ≥0 and S_j=∫_(I_j)Q(v_j)dt/R_j. Integrate the exact Z′ over the complete interval, including negative returns, obtaining ∆Z=R_j. Then
    |S_j−1| ≤ [(6c₀√(2E₀) K_j^(5/2)+2νK_j²)/R_j] m_j.
For K_j=K₀2^(2j/5), K_j^(5/2)/R_j=K₀^(5/2)/Z₀ and K_j²/R_j=(K₀²/Z₀)2^(−j/5). Disjoint I_j and E′=−2νZ yield the exact requested
    Σ_(j<n)|S_j−1| ≤ C* [E(0)−E(t_n)]/(2ν),
    C*=[6c₀√(2E₀)K₀^(5/2)+2νK₀²]/Z₀.              (2)
No claim the error has a definite sign. In particular S_j→1 and its absolute deviations are summable on a putative infinite record history. This 2/5 power is the maximal exponent for the simple uniform coefficient bound based on ordinary energy; slower is allowed. A stronger actual time-energy tail can permit higher analytic cutoffs (§3).

## 2. Direct high receiver and all three conserved-moment transfers
This independently checks the bridge to actual high storage and the zonal ledger. At fixed K, set N_v=−v·∇v, F_v=ΠN_v, F_m=−Π[(l·∇)v+(v·∇)l+(l·∇)l]. Then the true equation restricted to the high field is
    v_t+νLv=P_>(F_v+F_m).
It is not the autonomous high self equation. Write X=||∇v||₂, Y=||∇l||₂, X²+Y²=G. Fourier gives ||v||₂≤X/K and
    ||l||∞≤c_U U K^(3/2), c_U=1/(π√6),
    ||∇²l||_(∞,F)≤c₁ U K^(7/2), c₁=1/(π√14),
    ||ω_l||∞≤c₀ U K^(5/2)
(the last follows directly from |ξ×lhat|=|ξ||lhat|, no extra √2).
For the high gradient contraction M_Z=〈Lv,F_m〉:
- l advecting v: integration by parts kills the undifferentiated advection, ≤c₀ U K^(5/2)X².
- v advecting l: both Leibniz terms ≤(c₀+c₁) U K^(5/2)X².
- l advecting l: only v_{K<|ξ|≤2K} can pair; ||Lv_{≤2K}||₂≤2K X, so ≤2c_U U K^(5/2)XY≤c_U U K^(5/2)G.
Consequently
    |M_Z|≤(2c₀+c₁+c_U) U K^(5/2)G.                  (3)
This is a pointwise upper on the actual total mixed HIGH receiver (not only the sum including low receivers). Thus its absolute temporal normalized integral is summable under the same (2) hypothesis.

The self force simultaneously satisfies 〈F_v,v〉=0, 〈F_v,ω_v〉=0, since F_v=Π(v×ω_v) (Leray eliminates gradient), with both tests solenoidal. Kinetic mixed contraction M_E=〈v,F_m〉: l advecting v cancels; v advecting l ≤c₀ U K^(1/2)X²; l advecting l ≤c_U U K^(1/2)XY. Helicity mixed contraction M_C=〈ω_v,F_m〉: rotational form l×ω_v cancels pointwise; v×ω_l ≤c₀ U K^(3/2)X²; l×ω_l ≤c_U U K^(3/2)XY. Hence
    |M_E|≤(c₀+c_U/2) U K^(1/2)G,
    |M_C|≤(c₀+c_U/2) U K^(3/2)G.                    (4)
For E_v=||v||²/2, C_v=〈v,ω_v〉, H_v=||∇v||²/2, exact:
    E_v′=M_E−ν||∇v||²,
    (C_v/2)′=M_C−ν〈Lv,ω_v〉,
    H_v′=Q(v)+M_Z.                                  (5)
On every disjoint record sequence with (2)'s weighted cost finite, the sums of ∫[K²|M_E|+K|M_C|+|M_Z|]/R_j are bounded by ONE constant times Σ K_j^(5/2)m_j/R_j. This uses one ordinary energy budget; it is not three independent payments. High self production redistributes energy and helicity internally while creating enstrophy. Viscous helicity contraction remains signed. Local zonewise versions keep the pressure and interface; these cancellations hold after global summation.

For any actual material label χ_i, H_{v,i}=1/2∫χ_i|∇v|², exact local equation on I_j:
    H_{v,i}′=〈χ_i∇v,∇P_>F_v〉+〈χ_i∇v,∇P_>F_m〉
             +ν〈χ_i∇v,∇Δv〉+(1/2)∫χ_i′|∇v|².
Sum over all zones gives (5) with no artificial physical donor deletion. The absolute bound (3) applies to the SUM of mixed terms; arbitrary spatial cancellation within that sum does not imply a bound on the sum of absolute zonal work. At each cutoff reset retain the actual high-storage jump. Global lost storage at t_(j+1) is ≤K_(j+1)² E₀ for nondecreasing K_j. For the present cutoff its normalized sum is finite by 2^(−j/5). Local jumps need not have a definite sign, but for the SAME nonnegative partition at the switch their total absolute size satisfies Σ_i|ΔH_{v,i}|≤(1/2)||∇(v_new−v_old)||₂(||∇v_new||₂+||∇v_old||₂)≤2 K_(j+1)√(E₀ R_(j+1)). This follows from pointwise difference of quadratic densities, sum χ_i=1, and Cauchy. After dividing by R_(j+1) the sum over switches is finite by 2^(−(j+1)/10), and remains finite under the capped adaptive multiplier in §3. No assumption of cancellation of independently refitted marker jumps. The [MID-ZONE-ABSOLUTE] q_i=H_{v,i}/R ledger retains the signed relative handoffs and record creation; the missing quantity is now the self sum (not the mixed global input).

## 3. Stronger necessary escape beyond R^(2/5), and matching continuous logarithm
Let m_j be as above, B_j=Σ_(k≥j)m_k, finite and B_j↓0 for an infinite record sequence. For any 0<θ<1 set
    b_j=min{2^(j/20),(B₀/B_j)^(2θ/5)},   K_j=K₀2^(2j/5)b_j.
This is a post-hoc actual-history diagnostic, not a future-free predictor or a change of PDE. Both factors are nondecreasing, b_j→∞. Since
    Σ m_j B_j^(−θ) ≤ ∫_0^B₀ x^(−θ) dx <∞,
the coefficient-weighted sum in (2) stays finite (K_j² term also bounded by 1+b_j^(5/2)). The direct high mixed transfers (3)–(4) are still summable. Additionally b_j≤2^(j/20), so K_j²/R_j≲2^(−j/10), ensuring cutoff resets and the low high-storage deficit remain finite. Hence every hypothetical singular trajectory admits diverging cutoff multipliers beyond R^(2/5) for which S_j→1 with summable deviations. No universal predetermined faster power is asserted.

Let R(t)=max_[0,t] Z, ρ=log(R/Z₀), w=1/(1+ρ). On I_j, R(t)≥R_j, so (1) gives directly ∫ w|Z′−Q(v_j)|/R finite, including partial last I_j. With q=Z/R≤1, dZ/R=dq+q dρ and q=1 dρ-a.e.; ∫ w dq=w(t)q(t)−1+∫q d(−w) ∈[−1,0]. Thus
    ∫_0^t w Q(v_(j(v)))/R dt = log(1+ρ(t))+O(1).     (6)
All returns are exact. No replacement of denominators in an arbitrary signed expression. Formula (6) also follows via (3), actual high storage, paid reset jumps and MID-ZONE-ABSOLUTE. In particular the weighted record sum ∑_(j<n) [log 2/(1+j log 2)] S_j=log(1+ρ_n)+O(1); this is a discrete necessary coefficient 1 (not the separate μ-weighted 3/2 coefficient).

## 4. GENESIS: helical two-invariant Gram, exact signed spectral separation
Now focus ONLY on the high self field v=v_j at a true time. Let U_v=||v||², G_v=||∇v||², A_v=||Lv||², C=〈v,ω_v〉 and J=〈Lv,ω_v〉. All real Hilbert inner products. Since F_v is perpendicular both to v and ω_v, use the actual orthogonal residual
    D_H²=min_(a,b)||Lv−a v−bω_v||²
         = A_v−G_v²/U_v−(J−C G_v/U_v)²/(G_v−C²/U_v).    (7)
For nonzero R³ field the two-by-two determinant U_v G_v−C²>0: equality would require a single signed curl eigenvalue, supported on a sphere of Lebesgue measure zero. For v=0 all work/ratios set to zero. Define
    β=D_H/√A_v,    γ=〈Lv,F_v〉/(||F_v||₂ D_H),
with γ=0 when denominator zero (then production zero). By both exact cancellations |γ|≤1, 0≤β≤1. This is force alignment with the actual two-invariant orthogonal spectral residual, not an asserted vorticity-strain angle ordering.

A second exact Beltrami defect follows from F_v=Π[v×(ω_v−r v)] for ANY scalar r. Optimize in L², r=C/U_v:
    a₀²=1−C²/(U_v G_v)=min_r ||ω_v−r v||²/G_v.
Optimize the gradient defect separately, r=J/G_v:
    a₁²=1−J²/(G_v A_v)=min_r ||∇(ω_v−r v)||²/A_v.     (8)
Both lie in [0,1]. They measure actual velocity-vorticity alignment at two derivative levels; the two optimizers test the SAME field, not two independent reservoirs.

The joint factor is κ=γ_+ β a₀. Its two spectral factors have the exact single normalized Gram form
    β² a₀² = det Gram(v,ω_v,Lv)/(U_v G_v A_v),
    Gram=[[U_v,C,G_v],[C,G_v,J],[G_v,J,A_v]].          (9)
Here L=curl² on solenoidal fields. In signed curl Fourier coordinates λ=±|ξ|, let dμ(λ) be the actual signed-curl energy spectral measure (nonnegative, total U_v). Then Gram is the moment matrix of 1,λ,λ², and exact expansion of the determinant gives
    det Gram=(1/6)∭[(λ₁−λ₂)(λ₁−λ₃)(λ₂−λ₃)]² dμ₁dμ₂dμ₃.
This is a moment diagnostic with three independent spectral integrations, NOT a count of physical resonant triads. It shows quantitatively why two signed curl levels are insufficient for this self-production contraction. For any two real roots r₁,r₂,
    D_H²≤∫[(λ−r₁)(λ−r₂)]² dμ.
Exact two-level eigenspaces can have zero residual on a torus; in R³ approximate clusters are covered by this estimate. Derivation uses true total all-high self term, all three positions. One cannot apply helicity cancellation to a lone M-M→H cell or omit pressure at a spatial interface.

## 5. Joint orientation–width–concentration gate, with full viscous sign
Fourier split / Agmon in R³ gives ||v||∞≤C_A G_v^(1/4) A_v^(1/4). (Split the Fourier L¹ norm at radius r; low ≤C√r√G_v, high ≤C r^(−1/2)√A_v; optimize r.) Therefore
    ||F_v||₂≤||v||∞ a₀√G_v,
    P(v):=〈Lv,F_v〉≤ C_A κ G_v^(3/4) A_v^(3/4).
Retain exactly Q=P−ν A_v. Optimizing A_v≥0 gives the universal positive-part bound
    Q_+≤C_* ν^(−3) κ⁴ G_v³, C_*=27 C_A⁴/256.        (10)
This is only the existing viscous term, fully consumed in this bound; no new reserve and no extra subtraction. On I_j, G_v≤2Z≤4R_j. If κ≤Λ R_j^(−1/4), then
    ∫_(I_j∩{κ≤ΛR_j^-1/4}) Q_+/R_j dt
       ≤C ν^(−3) Λ⁴ ∫_(I_j) Z dt.
Summable across all disjoint records. R_j carries units; Λ has the corresponding fixed data-dependent units.

Spatially, at the same actual time put M_K=sup_x ||v||_(L³(B(x,c/K))) for a fixed sufficiently large universal c. Cover by cubes of side 1/K with bounded-overlap enlargements. For w_r=ω_v−r v (high-supported), local Hölder and Sobolev give
    ||v×w_r||₂² ≤ C M_K² [||∇w_r||₂²+K²||w_r||₂²]
                 ≤ C′ M_K² ||∇w_r||₂².
Last inequality is global high-pass Poincaré (not a local Dirichlet boundary assumption). Optimize r=J/G_v and project:
    ||F_v||₂≤C_L M_K a₁√A_v,
    Q≤(C_L γ_+ β a₁ M_K−ν) A_v.                     (11)
The global force may be nonlocal; local cubes are diagnostic and carry bounded-overlap costs, not independent NS subdomains. The supremum identifies a necessary concentrated region but not which specific dye/marker region supplies the actual work.

For every fixed Λ>0, the only times capable of supplying the nonsummable positive self-work satisfy the JOINT exceptional conditions
    κ>Λ R_j^(−1/4),   γ_+ β a₁ M_K>ν/C_L.            (12)
Indeed outside (12), (10) is summable or (11) gives Q≤0. Since S_j→1, on each sufficiently late complete record
    (1/R_j)∫_(I_j∩(12)) Q_+ dt ≥ 1−o(1).             (13)
Negative work elsewhere is retained in S_j, not silently turned into a gain. Equation (13) is a necessary class, not a positive fraction assumed across all actual times. Quantitatively a ball of radius C/K must then contain high kinetic mass
    ||v||²_(L²(ball)) ≥ c ν⁴/[R_j (γ_+ β a₁)^4].
Use local ||v||₃²≤||v||₂||v||₆, local Sobolev with K term, and global K||v||₂≤√G_v≤2√R_j. Approximate the supremum if needed. No claim this mass cannot be regenerated cheaply across records. Also M_K≤C K^(−1/2)√G_v by volume and global Sobolev, hence positive Q requires K≤C(γ_+ β a₁)² G_v/ν². This strengthens the geometric restriction when using the larger actual-history cutoffs.

**A genuinely excluded subclass.** If the actual high field is concentrated in one signed curl band |λ−r|≤ε|r|, ε<1, with no tail for this example, a₀≤ε/(1−ε), β≤[ε/(1−ε)]² by (7)–(9). Thus κ≤[ε/(1−ε)]³. Uniform ε≲R_j^(−1/12) on all late productive times makes their normalized self work summable by (10), contradicting S_j→1 if the complement cannot produce. For tails use the exact weighted moments a₀²≤∫(λ−r)²dμ/G_v, β²≤∫(λ−r)⁴dμ/A_v, rather than a guessed minority sign. More generally the normalized determinant in (9) bounded by C R_j^(-1/2) on every late time excludes the entire regime, independent of how helicities mix. No proof that the actual dynamics enforces this narrow/small determinant condition. One can similarly use (11) to exclude uniformly subcritical local γβa₁M_K.

## 6. Block deficit criterion and explicit necessary cost
Use MID-MM-CYCLE's whole-field width estimate for this same v:
    s²=G_v/U_v,    d²=A_v/G_v−s²,
    b=min{(2π)^(-1/2),√(d/s)}.
It gives P(v)≤G_v^(3/2)d^(3/2)b. For Q>0 in particular
    (ν²s⁵/G_v)^(1/4)<d<G_v/(2πν²).
Define one net quadratic-moment/actual-orientation upper rate, on I_j,
    L_j = [ min{√G_v d^(3/2)b, C_A κ√G_v (s²+d²)^(3/4)}
                 −ν(s²+d²) ]_+/R_j .
Set zero at G_v=0. Q/R_j≤G_v L_j. Here (10) is NOT added to (6); L_j takes the minimum of two valid bounds on the SAME production and retains the same viscosity. With B_j^v=∫_(I_j)G_v dt and ∑B_j^v≤E₀/ν, write L_j^*=esssup_(I_j)L_j. Then
    S_j≤B_j^v L_j^*.
Necessarily Σ_(j late)(L_j^*)^(−1)≤2∑B_j^v<∞, since S_j≥1/2 eventually. For any C, indices with L_j^*≤C(1+j) therefore have finite harmonic sum. This is a true necessary exception class on ANY infinite record sequence, stronger than just pointwise large width. L_j^* may be infinite (its reciprocal zero), and no uniform actual upper proved.

There is also a no-supremum block version. Let w_j=log2/(1+j log2) on J≤j<2J. By (2),
    Σ w_j S_j = log 2+o(1).
But one Cauchy inequality gives
    Σ w_j S_j ≤ [Σ_(block) B_j^v]^(1/2)
                 [Σ_(block) w_j² ∫_(I_j) G_v L_j² dt]^(1/2).
Thus necessarily
    Σ_(block) w_j² ∫ G_v L_j² dt ≥ (log2+o(1))² / Σ_(block)B_j^v →∞. (14)
The reciprocal of the actual time-energy cost diverges, because the blocks move toward T* and ∫Z finite. A uniform bound of that second factor on an unbounded sequence of blocks would close this route; it is not yet available. Likewise an actual bound on (13) by 1−δ_j with δ_j≥0 and Σδ_j=∞, after summable complement, contradicts (2). Merely proving O(log) with unspecified leading constant is insufficient; the continuous coefficient is 1.

## 7. Actual jerk, heat memory and zone regeneration: no false decoupling
With A_src=P_>(F_v+F_m), the full high equation gives the exact identity
    (∂t−νΔ)F_v=−Π div[A_src⊗v+v⊗A_src−2νΣ_l∂_l v⊗∂_l v].
Equivalently its time derivative is the true Fréchet derivative DF_v[v_t]; Q′=〈Lv_t,F_v−2νLv〉+〈Lv,DF_v[v_t]〉. Here the mixed source is still present in the jerk. Its scalar budget (3) does NOT prove its derivative or separate spatial components small. For the same fixed I_j and τ∈I_j,
    v(τ)=e^(−ν(τ−t_j)L)v(t_j)
              +∫_(t_j)^τ e^(−ν(τ−r)L)P_>[F_v(r)+F_m(r)]dr.
Pair this entire true response with L F_v(τ)/R_j and integrate in τ. The initial boundary plus both actual causal force histories give exact P(v)/R_j. The viscous term −ν||Lv||²/R_j retains all their cross products, once. Fubini gives one common future adjoint for the source at r; split source through actual spatial labels only with the full Leray/projector/marker corrections of MID-MULTILEVEL. Cannot delete the mixed Duhamel input just because (3)'s signed mixed high receiver is paid. This provides a concrete algebraic target for bounding the regeneration in (12), including all histories and pressure. Similarly the previous H-block μ clock must be connected by an actual identity, not by comparing signs of differently normalized functionals.

**STATUS:** CORE (1)–(6) PASS independently, including constants, all returns and adaptive cutoff option. GENESIS: exact two-invariant residual and helical Gram (7)–(9), concentration and actual moment/orientation gates (10)–(14), genuine excluded subclasses and a necessary exceptional regime. No proof the remaining fully coupled high self sector cannot persist. No claimed global regularity, no use of protected ¾D₃.
