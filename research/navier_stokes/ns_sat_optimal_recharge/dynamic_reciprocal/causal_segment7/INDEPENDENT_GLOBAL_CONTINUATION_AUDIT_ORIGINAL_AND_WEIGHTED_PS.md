# Independent global continuation audit: original master and weighted pressure-stress route

Scope: arbitrary fixed divergence-free smooth admissible R³ datum in local strong class, ν>0, unforced NS. CMI smooth rapidly decaying data are in this class. Audit of *logical continuation*, not a claim that every earlier research estimate has independently been verified. In particular original master inequality and its functional ownership are premises of conditional route A; no compiled proof of those hypotheses substituted here. Review current main 1086bdaa, weighted ledger b1432cfc, pressure jerk-free PS 34d7997, low donor/projection 62e918, first gradient 8f37e4, additional rank-one low velocity d992ad4. No numerical proof, no future regularity assumptions. Full J_E/A and ¾D3 protected. Distinct routes below cannot be stacked to count twice.

## DOKAZANO, foundational original clocks independent of future higher norms

Suppose a finite maximal smooth strong time T* exists. Work on arbitrary compact prefix [0,t] strictly before T*. U=||u||²₂, Z=||∇u||²₂=||ω||²₂, A=||Lu||²₂, L=−Δ; P=⟨N,Lu⟩ with N=−𝓟(u·∇u). Exact energy U′=−2νZ and enstrophy Z′=2P−2νA. If U or Z vanishes at a smooth time, the datum there is identically zero on R³, and zero solution continuation is immediate. Otherwise all reciprocal formulas available on compact prefixes, NOT uniform positive U floor to T*.

Using R³ Sobolev, |P|≤||u||₃||∇u||₆||Lu||₂ ≤ C_s(UZ)^(1/4) A, with finite explicit product of Sobolev constants; choose b_*=(ν/(2C_s))⁴. If B=UZ≤b_* at any smooth time, Z′≤−νA while B stays in that basin since U′≤0, Z′≤0, by continuous strict absorption and first crossing (use slightly larger threshold where Z′ still negative). Thus uniform H¹ and standard local H¹ strong continuation exclude finite maximal T*. Consequently on any hypothetical finite maximal history B>b_* at all times and Z>b_*/U0. No U lower: U may approach zero but Z must then grow. This is only exclusion of a genuine small-product hitting basin, not proof every history reaches it.

Energy gives ∫₀^{T*} Zdt≤U0/(2ν). Ordinary Sobolev/Gagliardo–Nirenberg and Hölder give |P|≤C||u||₆||∇u||₃||Lu||₂≤C Z^(3/4)A^(3/4). Divide enstrophy equation by Z², Young with exponents 4/3 and 4:
 Z′/Z² + ν A/Z² ≤ C_ν Z.
Integrating as −(1/Z)′ gives ∫₀ᵗ A/Z² ≤ν^-1[C_ν∫Z +1/Z(t)−1/Z(0)]≤C(u0,ν), uniform in t<T*. Furthermore ∫|Z′|/Z²≤C∫(A/Z²)^(3/4)Z^(1/4)+2ν∫A/Z² is finite by two clocks. This is not an estimate of ∫A or future Z.

## UVJETNO, route A: original unnormalized master

Assume actual original coercive S_net ≥Y3=||u||₃³/3, and complete inequality with proved compatible owner masks
 S_net′ +¾D3 +Q_unused + I_transfer ≤ C0 S_net+B_known+R_rem.
Here D3=ν∫|u|(|∇u|²+|∇|u||²). To use this inequality, require Q_unused≥0, B_known an upper integrable budget, and **cumulative lower bound** on the full signed I_transfer or an exact retained telescope with lower-bounded endpoint. Signed transfer is not automatically nonnegative and may not be simply dropped. Require C0≥0 integrable (or finite constant). All identities/inequalities valid on [0,t] uniformly to T*, not on fixed numerical grid. Also require S_net finite initially and real AC on smooth prefixes.

If ∫₀ᵗ R_rem ≤C+∫₀ᵗ gS_net with nonnegative integrable g (data dependent), then integrate and ordinary Gronwall gives uniform S_net and ∫D3. If instead ∫R_rem ≤C+∫g(S_net+S*)log(e+S_net/S*) with fixed S*>0, combine C0 into the same nondecreasing f(y)=(y+S*)log(e+y/S*)≥y. The integral inequality S_net(t)≤C'+∫(C0+g)f(S_net) yields uniform bound by comparison to AC majorant h≥S_net, h′≤(C0+g)f(h). The Osgood integral ∫^∞1/f diverges. Iterated log variants require actual divergence, not just small finite powers. The signed cumulative form suffices; no absolute estimates on R_rem required. Then integrate original master for ∫D3; reserve unchanged.

For v=|u|^{3/2}, ||∇v||²₂=(9/4)∫|u||∇|u||²≤9D3/(4ν), so Sobolev yields ||u||₉³=||v||₆²≤Cν^-1 D3 (weak chain rule at zero by regularization). Thus u∈L³_t L⁹_x. Direct H¹ estimate (avoids endpoint theorem on this route): |P|≤||u||₉||∇u||_{18/7}√A≤C||u||₉ Z^(1/3)A^(2/3)≤(ν/2)A+Cν^-2||u||₉³ Z. Gronwall bounds Z uniformly and ∫A finite. Uniform H¹ local lifespan from strong solution theory depends on ν and H¹ bound; choose earlier time within this positive lifespan of T*, uniqueness extends original solution beyond T*, contradiction. Parabolic smoothing/bootstrapping on positive times gives standard smoothness and pressure from Riesz pressure reconstruction up to temporal additive constant. This is the valid *conditional* continuation link, including U→0. It does not show the actual bJ_other+V_mixed,fresh+U_actual_unmatched satisfies the cumulative estimate or the original full ownership ledger. No proof replaced by an assumed equivalent lemma.

## DOKAZANO, exact scalar record chain for route B (same original I, alternative ledger)

Set Bprod=UZ (distinct entropy B), c=Z/U, ds/dt=2νc, m=A/Z, k=P/Z−νm, χ=k/(νc), Kc=m/c≥1 by Cauchy. Exact U_s=−U, Z_s/Z=χ, c_s/c=1+χ, (log Bprod)_s=χ−1. On smooth prefixes s(t) is strictly increasing AC, U(s)=U0e^-s. No requirement total s finite; when U→0 it diverges. If Bprod bounded even U→0, interpolation ||u||₃≤C Bprod^(1/4) gives finite L∞_t L³_x. Standard *endpoint* strong continuation criterion (Escauriaza–Seregin–Šverák) applies to that bound for full R³ suitable/strong finite-energy solution. It is not the elementary small-product inequality unless Bprod below b_*. If using this theorem rather than direct H¹, cite it and its hypotheses explicitly in final proof; not claim uniform H¹ via elementary energy alone from merely finite Bprod. The chain must also cover data with unbounded K_c (not constrained here).

Define ξ=(χ−1)_+/χ on χ>1 and zero otherwise. G(χ)=χ−1−logχ for χ>1 and zero otherwise. G≥0 and C¹ across threshold. With original I(0)=0, I_s=ξ(χ_s+χ)=G_s+(χ−1)_+ exactly. Let L=log(max_{0≤σ≤s} Bprod(σ)/Bprod(0))≥0. Running maximum of AC function is AC locally, dL=L_s ds supported on actual records, 0≤L_s≤(χ−1)_+. This includes maxima between numerical samples, off-record growth and arbitrary accumulating episodes. Thus
 I(s)=G(χ(s))−G(χ0)+∫₀ˢ(χ−1)_+dσ ≥L(s)−G(χ0).
The stronger identity includes positive off-record accumulation V_off=∫[(χ−1)_+−L_s]≥0.

For PS, F0=Kc+(κ/2)(Y+1/κ)^2≥0, e_h=U E_h/(2ν²Z²)≥0, S_p=ξ(F0+e_h)≥0 for locally AC κ>0. Define J=I+S_p. Then
 J=L+G+V_off+S_p−G(χ0).
For w=(1+L)^−1, exact AC IBP on [0,s]:
 ∫ w J_s ds = log(1+L) + [w(G+V_off+S_p)]₀ˢ −∫w_s(G+V_off+S_p)ds.
All final and integral terms nonnegative; initial finite. Therefore ∫w J_s≥log(1+L)−[G(χ0)+S_p(0)]. No assumption ξ_s≤0, no discarding activation, no segmentation necessary. Works countably many reactivations and incomplete cycles; s→∞ allowed.

**First unclosed obligation in this route**: from exact PS, let ℕ denote whole signed RHS minus all reactions on LHS, excluding J_s itself, with actual ownership and weights. Then J_s=ℕ exactly. It is sufficient to prove
 sup_{t<T*} ∫₀^{s(t)} w ℕ ds < ∞
 or more weakly ∫w ℕ ≤log(1+L)−Φ(L)+C with Φ→∞, uniformly for ONE datum, all ν>0. This forces L bounded. Alternatively subtract proved paid contributions once and establish same bound for genuine signed unclosed residual with adjusted finite constants; if some known terms only controlled by a record-dependent bound, keep that bound at its actual coefficient. This is a *goal* not another proved lemma. Pointwise positivity of individual reactions not necessary, but total signed sum needed.

Exact ℕ, in joint-square convention, retains
 ξ(Q_sp+κY Q_K,sp+hat p_l+(1+κY)y_e,l−P0−κP1)
 + ξ/(4ν³c² Z)(C_h+P_ex+M_mov)
 + ξ/(2ν²c² Z)(−D_h/2+⟨H_h,G_eff⟩)
 − ξ(1+2χ)e_h + ξ_s(F0+e_h)+ξκ_s(Y²/2−1/(2κ²)).
Here P0,P1 are scalar polynomials, NOT pressure mean P_0. C_h can instead be merged with G_eff once as V_H, after actual source-only paid low components. All terms retain original signs. Original NF jerk cancellation removes full clipped jerk and its matching stock/damping together; no credit for prior jerk paid separately afterward. Choosing κ=κ0(1+L)^−1/2 pays positive shift part of κ_s with harmonic w but does not pay ξ_s or adverse P1. The proof of U_s and pressure normalization uses ν>0, and cannot be extended by setting ν=0 in normalized laws.

On hypothetical singular histories, paid high E_h exchange and motion (34d7997), low donor/low Reynolds alternatives (62e918), actual low pressure overlap (8f37e4), actual low undifferentiated velocity (d992ad4) use only original clocks above under their stated cutoffs. These are disjoint paid sectors or alternative budgets; exact high pressure geometry and transport remain on complement. A conditional pressure or density selector does not give full cover. All-history weight w≤1 helps those absolute finite sectors, but it does not by itself control ∫ξ_sF0 or ∫ξ_s e_h when a stock is unbounded, nor all high bilinear/geometry or adverse mixed viscosity. The direct bound ℕ by its own endpoint is identity, not proof of target.

## OPOVRGNUTO / NUMERIČKI / OTVORENO

1086bdaa exact CORE and independent replay: real compact smooth local finite histories exhibit positive true normalized pressure stock growth C−4pE_p in the small-viscosity/reference limit and actual positive full signed PS endpoint on chosen growing-record interval. Thus universal instantaneous absorption by inner pressure square or pressure normalization is false, and uniform upper bound depending ONLY energy, ν, ε, horizon across distinct initial data is false on the exhibited scaled families. Initial higher norms vary; this does NOT refute C(u0,ν,T*) on one fixed history. Do not treat opposite leading completed norm signs as separate independent dissipation. It neither proves singularity nor disproves cumulative control. The finite compact localization certificate with enormous L and B is an existence/sign transfer on a fixed prefix, no arbitrary-history theorem. Numerical NEMESIS/P4 controls (including periodic continuum interval certificates) cannot certify a universal R³ norm bound or CMI conclusion.

OPEN exact minimal unresolved quantifier for route B: one arbitrary fixed initial datum, any t<T*, actual coupled full ℕ (minus truly paid pieces) with harmonic weight, all χ/Kc/entropy branches, full U→0 possibility and arbitrary regrowth; establish either finite cumulative upper bound or strict divergent deficit relative to log(1+L). The analytic pressure and mixed-source residual is not eliminated by local signs or renamed as another assumed clock. Route A's original R_rem remains separately unproved. No verified implication from a mere bound of one PS pressure subledger to original coercive S_net; instead route B can bypass route A using its own proven record link and standard endpoint continuation, if full weighted gate is closed.

GLOBAL REGULARITY — OPEN.
