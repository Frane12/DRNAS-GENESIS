# DRNAS — zajednički blok: jednaka toplinska stopa trojki, tlak i jedinstveni izvor
31.12.2026. **GLOBAL REGULARITY — OPEN.** Priority 1 from Frane's instructions, source HEAD 95980293d15f5850457c25f97544ac6499879024. Independent CORE audited [pressure donor reuse](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) (9),(14)–(19a); we derive exact signed σ-coarea and history grouping, the requested uniform block lemma, a sharper same-time high-cost pressure regime and a common recent-source dual criterion. Instantaneous pressure/self sign incompatibility is false; exact countertest below. No new reserve, ¾D₃ untouched. Companion NEMESIS numbers separately filed.

## 1. One fixed actual sequence; σ-coarea of complete signed cycles
Use one smooth unforced R³ NS evolution on [a,T*) with positive ν and Z(a)>0, actual first records R_j=2^jZ(a), I_j=[t_j,t_(j+1)), m_j=∫I_j Z, m_*=E(a)/(2ν), μ_j=m_j/m_*. For each j, FREEZE v_j=P_{>K_j}u with K_j=K₀2^(2j/5) not only on I_j but all the way back to **a** when testing its history. F_v+F_m is actual full adjusted force for that fixed cut. All projections and full pressure retained. No projection of an independently imagined source. Use Θ_j from the original common front; further restrictions require paying their true lost front.

See [MID-TRIAD-PHASE](MIDDLE_CORE_RESONANCE_TRIAD_PHASE_AND_REGENERATION.md): complete signed symmetrized complex T(p,q,r;t), r=−p−q, P(v)=Re∫∫T dpdq. At fixed p,q put σ(p,q)=|p|²+|q|²+|p+q|²; it is positive definite on R⁶ and ∇_(p,q)σ≠0 except origin (excluded by the high cut). Define the signed pushforward density
    bar T_σ(t)=∫_(σ(p,q)=σ) Re T(p,q,−p−q;t) dℋ⁵/|∇σ|.
Define bar J_σ similarly from the COMPLETE sum of all three source replacements J_self+J_mixed. Coarea gives ∫ bar T_σ dσ=P(v); absolute value *after* grouping can be smaller than ∫∫|T|. The level measure is not an unweighted surface area, and a single σ level is not a spatial zone. Permutations and real conjugacy leave σ fixed. On T³ the same statement is the discrete sum with native lattice conventions, no continuum Fourier constants applied.

On fixed record cutoff, actual triad evolution T′=−νσT+J implies the exact distributional (and almost-everywhere integrable mild) law
    bar T_σ′=−νσ bar T_σ+bar J_σ.                      (1)
For smooth finite prefixes all needed Fourier convolutions and derivatives are integrable; alternatively first use compact frequency tests and the mild law. For measurable RECEIVER times D⊂Θ_j, define
    W_{j,D}(σ,s)=∫_(D∩[s,t_(j+1)]) e^(−νσ(t−s))dt.
This nonnegative W satisfies W′=νσ W−1_D(s) a.e. and W(tend)=0. Fubini, or the exact adjoint product identity, yields
    X_σ(D)=∫_D bar T_σ(t)dt
           = W(σ,a)bar T_σ(a)+∫_a^tend W(σ,s)bar J_σ(s)ds.           (2)
In (2) all source times remain, even those before t_j or outside advancing front. This is the exact shared signed response at equal thermal rate, not a sum of separately positive old impulses. The initial term summed IN ABSOLUTE VALUE and divided by R_j is ≤C_a |D|/R_j≤C_a m_j/R_j², since a is smooth and Z≥R_j on D; it is summable. This estimate must be used on WORK before dividing by a possibly vanishing amplitude. Resetting the time integral at t_j would require returning the true boundary for the fixed mask for that record.

Let A_D=∫_D∫∫|T|, τ_D=∫∫|∫_D T|/A_D, η_D=Re∫∫∫_D T/∫∫|∫_D T| (zero when denominators vanish), and
    λ_j(D)=∫(X_σ(D))_+ dσ / A_D.
Direct triangular inequality gives
    0≤(η_D τ_D)_+≤λ_j(D)≤τ_D≤1,
    λ_j(D)≤τ_D(1+η_D)/2.                              (3)
For the last equality bound use ∫(X)_+=(∫|X|+∫X)/2, ∫|X|≤τ_D A_D, ∫X=η_Dτ_D A_D. The first lower bound shows λ is NOT an improvement over the known exact global signed factor when that has already been computed; the benefit over τ is a structured upper with a genuine common Duhamel kernel. One can bound positive σ-received work by initial absolute term plus ∫[∫W bar J]_+ dσ. This preserves intra-level and temporal sign cancellations; never replace by ∫ W(bar J)_+ before testing cancellation without marking a weaker upper.

For disjoint D1,D2, numerator is subadditive and denominator additive, so λ(D1∪D2)≤[A_D1λ(D1)+A_D2λ(D2)]/[A_D1+A_D2] when nonzero. Cancellation across D1/D2 can improve it further. λ itself and its fourth-power cost are NOT additive in time. Recompute on the same proposed D_j.

## 2. CORE independent PASS: uniform subset and dyadic block lemma
We independently checked the constants and signs in 95980293 (9),(14)–(19a): short-age exponent −1/4 from grad heat L²→L³ (−3/4) and adjoint L^(3/2)→L³ (−1/2), beta B(1/4,1/2), comparison of shifted positive decaying kernels with aligned origin, normalized overlaps 2r^(1/4),4(r^(1/4)−r^(1/2)),r^(1/2), correct c_i=R_i ∫||f_i||_(3/2)/ν³. Source-time rather than receiver-time index, no erased negative return. Uniform subsets under (17) checked below. No separate local pressure projection from (14).

Let y_j(D)=∫_D Y/R_j, so 0≤y_j≤1 and 1−y_j(Θ_j)≤Cμ_j by the same-front lemma. Use the actual complete triad upper from MID-TRIAD-PHASE:
    |Y−Q_v|≤C R_j Z,  ∫_D P(v_j)≤λ_j(D) A_D,
    A_D≤C_A∫_D βa₀ G^(3/4) A_v^(3/4),
with G=||∇v||², A_v=||Lv||². Use the ENTIRE actual viscosity of Q_v only once on these receiver times. Optimizing c A_v^(3/4)−ν A_v gives exactly 27c⁴/(256ν³). Thus with the attachment's convention (C_* external)
    F_j(D)= λ_j(D)^4/(ν³ R_j μ_j) ∫_D(βa₀)^4 G³,
    y_j(D)≤ C μ_j+C_* μ_j F_j(D), C_*=27 C_A⁴/256.     (4)
If instead using C_j^phase/D divided by μ as in the other notation, absorb C_* into F. All completed records have μ_j>0. Null denominators, empty D and nontrivial return intervals handled as stated; ∑μ_j≤1.

For D'=Θ_j\D, actual pressure test B_j^p(D') from (14),(17) yields
    y_j(D')≤ B_j^p(D')+e_j,  e_j≥0, Σ e_j<∞           (5)
uniformly over every measurable D'. To verify no hidden dependence on D: from (17), (1−a_j)√y'≤√B+e⁰_j, a_j=Cq_j^(3/4), e⁰_j=C_data√m_j[(1+j)^−3/4+(1+j)^−1]. If B≥1 immediate y'≤B because y'≤1. If B<1, √y'−√B≤a_j+e⁰_j, sum of roots≤2, hence y'≤B+2(a_j+e⁰_j). No large denominator constant. Both errors summable by time-energy and Cauchy. Finite early j absorb into e_j. This result is independent of attainment of best D.

With d_j(D)=(1−B_j^p(D'))_+, combine actual disjoint receiver times:
    d_j(D) ≤ C μ_j(1+F_j(D))+e_j, hence
    Σ_j sup_(D⊂Θ_j) d_j(D)/(1+F_j(D)) <∞.             (6)
The supremum has a uniform bound, no measurable selection across j required. If Θ empty infinitely often, (1) would already contradict finite Σμ_j. For any one sequence of receiver masks on J≤j<2J, Cauchy and d≤1 give exactly
    (Σ d_j)^2 ≤ [Σ d_j/(1+F_j)] [Σ d_j(1+F_j)]
              ≤ [Σ sup_D d_j/(1+F_j)] [J+Σ F_j].     (7)
First factor tends zero on any hypothetical infinite record history. Thus positive average deficit on infinitely many blocks forces ΣF/J²→∞ on those blocks. The desired reverse bound with same choices is NOT supplied by this algebra. A positive deficit with no simultaneous cost control is insufficient.

## 3. GENESIS: necessary superlinear phase cost and pressure on the SAME advancing times
Define the attachment's g_j(t)=m_*(βa₀)^4 G³/(ν³ R_j Z) on Θ_j. For D_j={g_j≤M_J J}∩Θ_j, F_j(D_j)≤M_J J (because λ≤1 and dπ=Zdt/m_j). Write μ_block=Σ_(J≤j<2J)μ_j→0. Choose M_J→∞ sufficiently slowly so M_J μ_block→0. This same choice is possible on every late dyadic block of a hypothetical singular path. Equations (4) and (1) give
    Σ y_j(D_j)=o(J),   Σ y_j(E_j)=J−o(J), E_j=Θ_j\D_j.  (8)
Using exact signed (15)–(16) rather than merely squared B^p, with absolute summable deleted terms uniformly on subsets,
    Σ_(block) ∫_(E_j) ℓ(t) ℘_j(t)dt = J−o(J),
    Σ_(block) (1−B_j^p(E_j))_+=o(J).                 (9)
Here E_j lies on the SAME times g_j/J>M_J→∞. Thus any hypothetical surviving regime is forced to maintain essentially the entire actual signed pressure reconstruction on the superlinear phase-geometric cost part, not just squared pressure on a disjoint hypothetical history. This does not prove that overlap impossible. It also shows why the proposed cheap sets cannot alone close the block: the needed pressure deficit on the complementary costly region is precisely missing.

**Local Gram refinement of the same pressure-time conclusion.** Use ζ_χ from the actual [local Gram gate](MIDDLE_CORE_FRONT_LOCAL_HELICAL_GRAM_AND_RELATIVE_ZONE_AUDIT.md) and define g_(χ,j)=m_* ζ_χ^4 G³/(ν³ R_j Z). Its valid pointwise Q_+ bound independently gives y(D)≤C m_j+C μ_j M_J J when D is where min(g_j,g_(χ,j))≤M_J J. The union of the two cheap sets is paid by the ONE minimum upper, not by using two complete viscous budgets. Thus (8)–(9) for actual signed pressure hold on the stricter complement where BOTH global g_j and the local weighted Gram cost exceed M_J J. We cannot claim F_j(D)≤M_J J for this larger cheap union under the original F_j definition (its integrand uses global βa₀); this is an alternative actual-work upper for the pressure-overlap necessity. No uniform bound on the actual local ζ_χ or pressure overlap yet.

### Source-age and source-strength narrowing, including off-front returns
For s∈I_i with receiver t∈I_j, j≥i+2, elapsed age≥|I_(i+1)|≥cν³/R_i² from standard Z′≤Cν^-3Z³ and complete first-hit integration. Age limit d_j~2^(−2j/3)(1+j) implies i≥j/3−(1/2)log₂(1+j)−C_data. This uses all negative returns and is independent of pressure signs.

We can additionally prove an actual pressure-gradient cap for every s∈I_i sufficiently late, not just front. Rescale at s by x=ν²y/R_i, time ν³τ/R_i² and velocity factor ν/R_i. Viscosity becomes 1, homogeneous ||∇ũ||₂²≤4 throughout the past window τ∈[-1,0] since the global record is ≤2R_i. This window lies after a for sufficiently late i. H¹ energy gives ∫||D²ũ||²≤C, select a past knot in early window with A=||D²ũ||² bounded. H² derivative estimate
    A′+||D³ũ||² ≤ C G² A,
using cancellation of transport, ∫|∇ũ||D²ũ|²≤C G^.5 A^.25 B^.75, B=||D³ũ||², and one Young absorption in this REGULARITY estimate (not a new reserve charged to growth). G bounded gives A bounded and ∫B≤C on the rest. H³ estimate
    B′≤C G² B+C A^.25 B^1.25
after absorption of top derivative, follows from commutators ∫|∇ũ||D³ũ|² and ∫|D²ũ|²|D³ũ|. A bounded, ∫B bounded → integrable coefficient B^.25; choose later past knot B bounded then Gronwall to 0. Thus at source s
    ||D^k u(s)||₂²≤Cν^(4−4k) R_i^(2k−1), k=1,2,3.
Using Leray bounded in homogeneous H¹,H² and Agmon on ∇p̃, ||∇p̃||∞≤C from those derivative bounds (differentiate ũ·∇ũ, use homogeneous Sobolev/Agmon). Scaling back,
    ||∇p(s)||∞≤C R_i³/ν⁴.                            (10)
No assumed off-front pointwise A(s) from Y positivity; the bound uses actual past smoothing under record cap. Only smooth finite prefixes. Constants universal after rescaling, not independent of fixed data for early cutoff.

The spatially retained pressure (14) requires |∇p|>V_j*/[(1+L_j)d_j]≈2^(7j/6)/(1+j)^3. Comparing with (10), source index must satisfy
    i ≥ (7/18)j − log₂(1+j)−C_data.                    (11)
This improves the age-only bound for the original spatially masked contraction. In conjunction with (9) in pressure donor reuse, actual signed reconstruction (9), and ∫ℓ²≤J/ν, it implies for all sufficiently late receiver blocks
    Σ_{⌊(7/18)J−O(logJ)⌋≤i<2J} c_i(G_i)^2 ≥ c J,       (12)
with G_i source-strength mask as in original (19). This is a new restriction on reuse: the high-cost simultaneous receivers require at least linearly growing square cost from genuinely later source cohorts, not one remote pulse. Still no finite upper on those pulses. The age-only bound can also be used with an unmasked whole-space pressure contraction: do NOT apply (11)'s spatial mask to an unmasked source without paying its low part. On shared receiver sets the discarded low pressure contribution ≤C V_j* has absolutely summable weighted error as (16), so the constructive unmasked pressure–adjoint alignment cannot be ignored either.

## 4. One combined source dual, not two independent energy budgets
We can make the requested pressure/phase competition one exact shared source test. This is a further sufficient TARGET, not a proof of its bound.

Let N(s)=−u·∇u(s), F=ΠN, ∇p=(I−Π)N. On a given block and any family D_j⊂Θ_j, define a_j(σ)=1_{X_σ(D_j)>0} from the complete SAME-history Duhamel (2). The upper ∫D P is the positive σ sum using this selector before division by R_j. For fixed source time s the complete source J is linear in A_src=P_{>K_j}F(s) (three factor replacements, both self and mixed). Define real test Ψ_F,J(s) by the exact linear functional
    〈f,Ψ_F,J(s)〉 =
       Σ_{j in block,s≤t_(j+1)} R_j^(-1) ∫ a_j(σ) W_{j,D_j}(σ,s)
             bar J_σ[v_j(s); P_{>K_j}Π f] dσ .        (13)
It is solenoidal by the actual projection of the source; take real pairing. Here bar J[v;f] means full three replacements with f, not a separately evolved f. Riesz representation can be obtained by Fourier convolution on finite smooth prefixes: W≤1/(νσ), derivatives on f grow at most |k|², and σ≥|k|²; Sobolev weights of the output distribute onto the smooth other two factors via the triangle inequality. If a desired norm is infinite its sufficient bound below simply fails. This definition keeps actual complete σ grouping and real weights. A selector a_j can depend on endpoint history; it is a proof test, not a forecast.

On D'_j=Θ_j\D_j, use age-only full gradient pressure
    ℘^age_j(t)=−∫_(admitted age range)〈∇p(s),K(t,s)〉ds,
restoring the low spatial pressure threshold complement as an absolutely summable error by (15)–(16). Define
    Ψ_p,J(s)=−Σ_{j in block}∫_{t∈D'_j, q_jH_j*≤t−s≤d_j} ℓ(t) K(t,s) dt.
This actual pressure test includes full actual drift and all source transits. Since pressure is gradient, replace by (I−Π)Ψ_p,J for the global source contraction; never treat a masked gradient as a gradient. Thus the exact shared test is
    Ψ_J=Π Ψ_F,J + (I−Π) Ψ_p,J.
Equations (2), (4)'s underlying signed Q identity, and (16) with uniform subset errors yield
    J−o(J) ≤ ∫_a^t_2J〈N,Ψ_J〉ds
              −Σ_j (ν/R_j)∫_(D_j) A_v dt + small old terms.         (14)
The old phase boundary is summable before dividing by amplitude, pressure old state already paid. Receiver sets disjoint; no second charge of viscosity. Ψ_F can additionally subtract any time-dependent full velocity and vorticity multiples under Π, since 〈F,u〉=〈F,ω〉=0 exact. Spatially dependent subtractions require actual interfaces. In homogeneous dual norm the solenoidal and longitudinal tests are orthogonal; this alone does NOT imply either sign is suppressed.

Actual raw N=−div(u⊗u) satisfies
    ||Λ^(−3/2)N||₂≤C||u⊗u||_(3/2)≤C||u||₃²,
    ∫_b^t ||Λ^(−3/2)N||₂²≤C[E(b)²−E(t)²]/ν.         (15)
Proof: Riesz times Riesz potential of order 1/2, Hardy–Littlewood–Sobolev, interpolation, E′=−2νZ. Both ΠN and (I−Π)N share the same ordinary force norm square; no extra force reserve. A joint H^(3/2) norm estimate would govern (14) with one Cauchy.

One can localize this joint price to a **moving** later source cohort. Take b_J=t_(⌊J/4⌋). The age-only pressure test has no s≤b_J for late J: t_J−b_J≥cν³/R_(⌊J/4⌋)²≫d_J. For the phase part, high σ≥3K_j² and W≤T e^(−νσ(t_j−s)) imply s≤b_J contributions exponentially small in 2^(.3J), since K_J²/R_(⌊J/4⌋)² comparable with 2^(.3J). All actual source derivatives on this early expanding prefix are at most polynomial in R_(⌊J/4⌋) by the past smoothing argument in (10), with the fixed early compact prefix bounded separately. More explicitly, Fourier L¹ Agmon and H^1/H² F bounds from G,A,B above ensure ∫∫|J|≤C_data(1+R_(⌊J/4⌋))^M for s≤b_J, uniformly in the frozen higher cut: each of the three replacements is bounded respectively by ||LF||₂||vhat||₁||ω||₂, ||Lv||₂||Fhat||₁||ω||₂, ||Lv||₂||vhat||₁||curl F||₂. Fixed ν constants included. Thus the polynomial is overwhelmed by the exponential heat factor even after summing J receivers. No old source has been silently deleted; its contribution is paid by true damping.

Drop only the remaining negative D_j viscosity for an upper in (14) and apply (15) on this same late source cohort:
    J−o(J) ≤ C √([E(b_J)²−E(t_2J)²]/ν)
            ||Λ^(3/2) Ψ_J||_(L²(b_J,t_2J)).            (16)
This shows a new necessary **joint recent-source price** at least J divided by the square root of the actual vanishing energy tail. In particular any family D_j on an unbounded block subsequence with the COMMON dual norm O(J) (after allowed neutral subtractions) would give a contradiction. This is a sharper target than bounding independent pressure/phase norms with separate paid energies. We have **not** proved that common dual norm upper or the original ΣF≤CJ² plus Σd≥δJ. It is not implied by force energy, by Leray orthogonality, or by σ grouping alone: both test components can grow and their geometry determines signed work.

## 5. Exact countertest of instantaneous pressure/self sign incompatibility
Do not assume the strong pressure mechanism has an automatic unfavorable sign just because high self production is positive. For fixed smooth terminal t, K(t,t−τ)=τ (u(t)·∇)b_t+o(τ) from (5). Integration by parts with div u=0 gives
    −〈∇p(t−τ),K(t,t−τ)〉
       = τ〈B_proj, u·∇∇p〉/√(2ZA)+o(τ),
    B_proj=−Π[(ω·∇)ω].
The sign is the quintic contraction J₀=〈B_proj,u·∇∇p〉. On T³ spatial means choose the legal solenoidal polynomial seeds
    U⁺=(-sin y,-sin x,cos y+cos(x+y)),
    U⁻=(-cos y−sin y,-cos x,cos x−sin x−cos y−sin y−sin(x+y)).
Exact rational Fourier convolution with full Π gives both P=1/4; J₀(U⁺)=9/80, J₀(U⁻)=−1/40. Independent SymPy reproduction [pressure_short_age_exact.py](donor_reuse/pressure_short_age_exact.py) executed, assertions pass.

Legal R³ transfer: choose nonnegative real even smooth compact φ positive near zero; narrow packets vhat_ε(ξ)=ε⁻³Σφ((ξ−k)/ε)Π(ξ)U_k. Real solenoidal Schwartz with positive distance from zero Fourier support. For the n-factor contraction (n=3 for P, n=5 for J₀), after multiplying by ε³ only resonant tuples survive, their common positive convolution integral of n φ factors. Nonzero intermediate projectors converge to the center symbols. At zero-centered intermediate in Adv(v,v) or Adv(ω,ω), divergencefree first factor yields X_p·q=X_p·(p+q), so the derivative supplies O(ε) while Π,(I−Π) remain bounded. There is no other discontinuous intermediate projector in J₀. Dominated convergence therefore preserves the sign of each finite nonzero limit. Fix small ε, amplitude sufficiently large at given ν to have Q>0. With cutoff below packet support the legitimate high self field equals full initial field, and on a short actual unique smooth NS prefix positivity and quintic sign persist by continuity. The short-age pressure response has either sign. This disproves universal **instantaneous** sign incompatibility, not the original retained nonzero age window (14) or an infinite record deficit. It is not a singularity witness.

## 6. Precise status
**DOKAZANO:** coarea (1)–(3), uniform subset lemma and block Cauchy (4)–(7), actual same-time superlinear pressure regime and narrower source cohort (8)–(12), single-source dual identity/necessary tail norm (13)–(16). **OPOVRGNUTO:** universal instantaneous pressure sign incompatibility (two legal full NS local witnesses). No assumption that sigma cancellation reaches the required rate. **OPEN:** existence on infinitely many blocks of SAME D_j with Σd_j≥δJ and ΣF_j≤CJ², or independent bound of the joint test in (16), equivalently an actual deficit in the recurrent common pressure–phase history. No extrapolation from finite replays. ¾D₃ untouched.
