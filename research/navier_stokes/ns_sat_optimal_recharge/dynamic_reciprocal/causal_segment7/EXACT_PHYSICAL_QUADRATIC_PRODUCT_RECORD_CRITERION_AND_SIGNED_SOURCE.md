# GENESIS — original physical quadratic product-record criterion and exact signed source

27 Dec 2026. **DOKAZANO** finite-time sufficiency of a weaker weighted quadratic physical source, precise energy-clock normalization and a full signed quadratic evolution with nonnegative endpoint and no ordering of episodes. **OTVORENO** actual universal upper bound of that signed source, global regularity. Neither J_E/A nor ¾D3 is spent.

All notation is the original physical one (raw U=||u||², Z=||ω||², A=||Lu||², B3=||∇Lu||², L=−Δ). Real smooth solenoidal unforced NS on R³, ν>0, on every classical prefix before a hypothetical finite maximal T*. U′=−2νZ, P=∫ω·Sω=⟨N,Lu⟩, Y=P−νA=Z′/2, c=Z/U, m=A/Z, p_e=P/Z, k=Y/Z=p_e−νm. Use nonzero fields U,Z>0 (zero field is trivial). No positive lower bound on U or terminal upper Z assumption. Let B_c=UZ, H_p=∇²p_actual, K_inst=UA/Z², χ=UY/(νZ²). The actual signed net product-growth source per physical time is

    G=p_e−ν(m+c)=k−νc=νc(χ−1).

U,Z before ratios are physical energy and enstrophy, not diagnostics normalized by ν.

## 1. Minimal true product-record quadratic and dimensional bookkeeping

Exact moment identities give

    (log B_c)′=2G.

Let B_*(t)=max_(0≤r≤t)B_c(r), L_B=log(B_*/B_c(0)). Running maxima are locally AC; on positive derivative of B_* a.e., B_c=B_* and B_c′=B_*′>0. Hence with R_B the true growing-product record mask,

    L_B′=2·1_RB G.

On this mask G>0, χ>1, Y>0. It also lies in true growing enstrophy records a.e.: if earlier Z achieved a larger or equal value, earlier U strictly larger would give previous B_c larger than current product. Thus K_inst=K_rec there. No converse or mandatory reentry.

Define a finite dimensionless energy measure

    dε_E=(2ν Z/U0)dt=−dU/U0,   ε_E([0,t])=(U0−U(t))/U0≤1,
    g=(U0/(νZ))G=(U0/U)(χ−1).

All physical quantities are from the same fluid history. Exactly

    dL_B=1_RB g dε_E.

Thus Cauchy–Schwarz in the **already existing** finite energy clock gives

    (L_B(t)−L_B(a))²
       ≤ ε_E([a,t]) ∫_(a,t)1_RB g² dε_E
       = 4 (∫ₐᵗ Z ds) (∫ₐᵗ 1_RB G²/Z ds).                  (1)

No new irreversible debit. In particular uniform finiteness of the physical quadratic

    J_B(t)=∫₀ᵗ 1_RB G²/Z ds
          =∫₀ᵗ 1_RB (Y−νZ²/U)²/Z³ ds

implies bounded L_B and uniform B_c. This is weaker than bounding the same integral on all positive G times, and J_B≤the previous total J_+=∫Y_+²/Z³. It permits indefinite nonmonotone raw production, since the *actual* net is taken before squaring. Uniform B_c suffices for finite maximal classical time continuation by the previously audited endpoint L∞_t L³_x theorem: ||u||₃≤C(UZ)^(1/4). No U floor needed. This is a sufficient continuation implication, not a proof of the required uniform quadratic.

A still weaker growth criterion follows from the tail in (1). If hypothetical unbounded L_B at finite T*, then for every fixed a<T*, with ε_E tail→0 as a↑T*,

    J_B(t)/L_B(t)² ≥
      (1−L_B(a)/L_B(t))²/[4∫ₐᵗ Z].

Take liminf t↑T*, then a↑T*: necessarily J_B/L_B²→∞. Thus J_B=O((1+L_B)^2) suffices; no finite total J_B is required.

## 2. Osgood-weighted quadratic and raw P versus P/Z

Let ψ(x)>0 continuous on x≥0 with Φ(l)=∫₀ˡ dx/ψ(x)→∞ as l→∞. Local AC chain and (1) apply exactly to Φ(L_B):

    Φ(L_B(t))−Φ(L_B(a))=∫ₐᵗ 1_RB g/ψ(L_B) dε_E,
    [Φ(L_B(t))−Φ(L_B(a))]²
      ≤ 4 (∫ₐᵗ Z)(∫ₐᵗ 1_RB G²/[Z ψ(L_B)^2]).

Hence uniform finite weighted J_B^ψ suffices, and even J_B^ψ=O((1+Φ(L_B))²) suffices by identical finite-energy tail argument. For example ψ(l)=1+l gives Φ=log(1+l) (arbitrarily slow divergences are possible but must remain Osgood). This is a genuine relaxation of a pointwise g≤Cψ gate; isolated large raw sources are allowed if their cumulative quadratic exposure satisfies the bound.

Since 0<G≤p_e=P/Z on actual product records, all these criteria can use the more restrictive p_e²/Z=P²/Z³ on that mask, in place of G²/Z. This is the natural physical normalization from the enstrophy-weighted finite energy clock. On unweighted finite physical time, ∫ p_(e,+)² dt finite suffices by ordinary time Cauchy to bound ∫p_(e,+)dt, hence log B_c and even log Z by their net identities. But ∫p_e² dt does not imply ∫p_e²/Z dt without a lower Z bound, nor is there a blanket converse. On true growing product records Z≥Z(0)>0, and the weighted criterion can be used without converting all-time norms. Pointwise P has different units: ∫P_+ dt finite (or uniform upper signed ∫P dt) directly bounds Z by
    Z(t)=Z(0)+2∫₀ᵗ P−2ν∫₀ᵗ A.
It is stronger than the normalized production requirement at high enstrophy; do not identify ∫P and ∫P/Z. A signed upper bound of ∫p_e dt already controls B_c via the actual log-product law, but cannot be inferred merely from energy loss. The weighted quadratic criterion retains the original normalization and needs only the actual record source.

The earlier log-energy clock σ=log(U0/U), dσ=2νc dt, is not necessarily finite, and

    dε_E=(U/U0)dσ,
    ∫_(0,t)1_RB g²/ψ² dε_E
      =∫_(0,t)1_RB (U0/U)(χ−1)²/ψ² dσ
      =(2U0/ν) J_B^ψ(t).

The finite known energy budget controls ∫(U/U0)dσ, **not** the reciprocal factor here. Merely integrating (χ−1)² against σ, or proving a bound in a different normalized clock, does not remove U0/U. In particular no positive lower U may be assumed. The representation is invariant under the exact fixed-ν NS scaling: U0 λ⁻¹, Z λ, G λ², time λ⁻², g and ε_E dimensionless; J_B λ, multiplier 2U0/ν λ⁻¹. On finite physical time the raw ∫p_e² dt has different scaling, not used as a disguised finite-energy cost.

## 3. Exact signed physical quadratic source with nonnegative endpoint

This part derives a useful all-history evolution for the requisite *net* quadratic, without supposing instantaneous dominance over viscosity or pressure. Let V_S=||Sω−p_e ω||₂² so ∫|Sω|²=p_e²Z+V_S. Let

    P_pr=−∫ω·H_pω,
    P_vis=ν∫[2Δω·Sω+ω·ΔSω]
         =−2νΣ_j∫∂_jω·S∂_jω−4νΣ_j∫∂_jω·(∂_jS)ω.

Full NS (material laws and pressure, as already independently derived in EXACT_ALPHA_PHYSICAL_NET_AND_ENERGY_DINI_PRODUCT_SECTORS.md) gives

    P′=p_e² Z+V_S+P_pr+P_vis,
    A′=2 G_A−2ν B3,
    Y′=P′−νA′.

No sign of the individual pressure or viscosity contractions assumed. The identity
    P_pr=−∫ω·H_p^0ω + (1/3)∫|S|²|ω|² −(1/6)∫|ω|⁴
retains actual anisotropy and divergence-free Poisson trace. Geometrically p_e is the mean actual stretching over normalized vorticity density, so its quadratic is the signed variance complement:
    p_e²/Z = (||Sω||₂²−V_S)/Z².
Thus replacing with ||Sω||²/Z² loses an exact nonnegative variance gain; neither full expression is known universally controlled by ∫Z.

Define H_G=(G/Z)_+ = (Y/Z²−ν/U)_+. Before positive part, differentiate the exact physical expression:

    (G/Z)′=(P′−νA′)/Z²−4k²/Z−2ν²c²/Z
      =[V_S+P_pr+P_vis−νA′]/Z²+(p_e²−4k²−2ν²c²)/Z.

Using p_e=G+ν(m+c), k=G+νc, expands **exactly** to

    (G/Z)′ = −3G²/Z + R_G,
    R_G=[V_S+P_pr+P_vis−νA′]/Z²
         + [2ν(m−3c)G+ν²(m²+2mc−5c²)]/Z.                (2)

The −νA′ term is the actual derivative of subtracted viscosity, i.e. −2νG_A+2ν²B3, not an available fresh dissipation credit. By AC positive-part rule globally, including level contacts,

    H_G(t)+3∫₀ᵗ 1_(G>0) G²/Z
      = H_G(0)+∫₀ᵗ 1_(G>0) R_G.                         (3)

This is the actual signed source on the complete positive net mask, no per-episode boundary terms, no division by G, no assumption of time monotonicity or pointwise geometric dominance. H_G is nonnegative. Any uniform upper bound for the signed right integral (or O((1+L_B)^2) bound in the weaker tail criterion) suffices for the actual record quadratic and hence regularity. The precise **open** task is to bound that signed R_G contribution from full dynamics, including its m,c, pressure and variance terms; original energy alone does not give it. In particular m² can be very large even on χ>1; dropping it as though viscosity already dominated would be incorrect.

For an Osgood gauge ψ nondecreasing C¹ (or locally AC with valid chain), weight (3) by w(t)=ψ(L_B(t))^(−2), nonincreasing because records L_B increase. Then

    w(t)H_G(t)+3∫₀ᵗ w·1_(G>0)G²/Z
      =w(0)H_G(0)+∫₀ᵗ w·1_(G>0)R_G+∫₀ᵗ w′ H_G.

The last term≤0, so no additional unfavorable moving-record boundary or new expenditure. A uniform signed upper bound only for this weighted source (or O((1+Φ(L_B))²) upper bound) suffices; the new weighted remainder is not presumed bounded. The mask is all G>0, so no summing unproven record-to-record discontinuities.

For comparison the simpler H_P=(p_e/Z)_+ has exact all-history identity

    H_P(t)+3∫₀ᵗ 1_(p_e>0) p_e²/Z
      =H_P(0)+∫₀ᵗ 1_(p_e>0){[V_S+P_pr+P_vis]/Z²+4νm p_e/Z}.

Either identity uses explicit joint signed geometry, not separate positive estimates. The latter covers a larger production mask and retains a positive mixed term; (2)–(3) target actual G and may be more economical. Do not combine the two as independent coercive payments.

**Precise minimum remaining objective:** prove a true cumulative bound on the actual finite-energy-clock quadratic g²/ψ² of net product records (even the weaker O(Φ²) growth bound), or on the signed full-mask weighted source from (2) sufficient for it. No previously proved source automatically supplies the reciprocal energy weight, and no new J_E/A or ¾D3 is used. **GLOBAL REGULARITY — OPEN.**