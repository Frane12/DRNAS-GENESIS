# Record-geometric weighted storage: closed weighted sector, unweighted continuation still open

**Exact continuum estimate for a smooth unforced divergence-free Navier–Stokes trajectory on R³, ν>0, before its maximal smooth time.** Use U=||u||²₂, Z=||ω||²₂, A=||Lu||²₂, B=||∇Lu||²₂ (L=−Δ in this line only), U'=-2νZ, Z'=2(P−νA), A'=2(GA−νB). Nonzero data; the zero solution is trivial. All integrals use this one trajectory. No new master-budget debit and no use of protected ¾D₃.

## 1. Standard actual gradient estimate and record barrier

The differentiated NS equation yields A'+νB≤Cν⁻¹ Z^(1/2)A^(3/2): after the pressure projection and exact advective cancellation, the nonlinear H² terms have the form bounded by C∫|∇u||∇²u|²; Hölder L³×L³×L³, interpolation between L² and L⁶, and Young give C Z^(1/4) A^(3/4) B^(1/2)≤(ν/2)B+Cν⁻¹ Z^(1/2)A^(3/2), adjusting constants. Fourier Cauchy yields A²≤ZB. Hence A'≤A^(3/2)(Cν⁻¹√Z−ν√A/Z). Above A≥C²ν⁻⁴ Z³, A'≤0. Let M(t)=max_{0≤r≤t} Z(r); M is locally absolutely continuous and nondecreasing. The barrier H(t)=max(A(0),C²ν⁻⁴ M(t)^3) is nondecreasing AC. On {A>H} A'≤0, so (A−H)_+'≤0 a.e. and its initial value is zero. Thus A≤H uniformly, without any assumption of a bounded future M.

With X=M/Z₀≥1, K=UA/M², U≤U₀, we have K≤C(u₀,ν)X. For every fixed κ>0, L_K=log_+(K/κ)≤Cκ+log X (Cκ≥0). Consequently sup L_K/X is bounded; if X→∞ then L_K/X→0. Stieltjes substitution for monotone AC X gives ∫L_K dX/X²≤∫₁^∞(Cκ+log x)dx/x²=Cκ+1, and ∫dX/X²≤1. This is a genuine bound on both storage terms, not an assumed future bound on K.

## 2. Existing finite clocks and the shared weighted viscosity

For a hypothetical finite singular time T*, the standard small-product hitting gate supplies a deterministic lower bound UZ≥b*>0: |P|≤C||u||₃ A≤C(UZ)^(1/4)A, so entering UZ≤(ν/(2C))^4 makes Z nonincreasing thereafter and gives H¹ continuation. Thus on a singular branch Z≥z*=b*/U₀ and A≥Z²/U₀≥a*=z*²/U₀; no positive lower bound on U assumed. By energy ∫Z≤U₀/(2ν). On this branch |P|≤C Z^(3/4) A^(3/4). Integrating (1/Z)'=−2P/Z²+2ν A/Z² and Young with |P|/Z²≤C(A/Z²)^(3/4)Z^(1/4) shows ∫ A/Z²≤C(u₀,ν). It also gives ∫|Z'|/Z²≤C. These are the existing paid clocks.

Set b=B/A, m=A/Z, c=Z/U, γ=c/m≤1, j=J_E/A=b−2c+c²/m≥0 (same J_E as original ledger). Since j≤b, divide the actual H² bound by A M:
ν∫₀ᵗ B/(AM)≤Cν⁻¹∫√(ZA)/M−∫ A'/(AM).
The first is at most Cν⁻¹(∫Z · ∫A/Z²)^(1/2). With f=log(A/a*)≥0, exact IBP gives −∫ f'/M=f(0)/M(0)−f(t)/M(t)−∫ f dM/M²≤f(0)/M(0). Therefore ν∫j/X=ν Z₀ ∫j/M≤C(u₀,ν). We do not add this estimate as a second debit to any original master-balance; it controls the existing weighted occurrence only. Also ∫|(log A)'|/X finite: positive variation dominated by the same H² clock, negative controlled by the weighted IBP with f≥0. Since UZ≥b*, c/M=Z/(UM)≤Z/b*, ∫|(log U)'|/X finite even U→0. These bounds imply ∫|n|/X finite from the exact n identity below.

## 3. Exact thresholded signed record identity, every reactivation

n=GA/A−νc(3−γ)=(log(AU))'/2+νj. Thus d log K=2(n−νj)dt−2dX/X. Let aκ=1{K>κ}. The Lipschitz positive-part chain rule for locally AC log K gives dL_K=aκ dlogK a.e.; on the level-set derivative vanishes a.e., so tangencies, arbitrary excursions and accumulation of intervals incur no jumps. Product rule:
d(L_K/X)=2aκ(n−νj)dt/X−(2aκ+L_K)dX/X².
Integrating from 0 to t yields exactly
2∫aκ n dt/X = L_K(t)/X(t)−L_K(0) + ∫(2aκ+L_K)dX/X² + 2ν∫aκ j dt/X.
Every term on the right is uniformly bounded on the hypothetical singular branch by Sections 1–2. No reset. The signed net and both signed variations are finite; in particular this yields no extra control for an unweighted critical source.

## 4. W and W_J, signed physical derivative, no imposed sign

Canonical Q=A/Z^(5/3), energy clock ds=Zdt, W=(log Q)'/Z, W_J=W+2ν(j−c)/Z. Use α=A'/A, μ=Z'/Z, g=GA/A, p=P/Z, b=B/A. Then
W=(α−5μ/3)/Z,
W'=(α'−5μ'/3)/Z−μW,
α'=2[(GA)'/A−gα−ν(B'/A−bα)],
μ'=2[P'/Z−pμ−ν m(α−μ)].
And Z W_J=2[g−5p/3+ν(5m/3−3c+c²/m)], so the B' contribution cancels **exactly**:
W_J'= (2/Z)[GA'/A−gα−(5/3)(P'/Z−pμ)+ν((5/3−c²/m²)m'+(2c/m−3)c')]−μW_J,
m'=m(α−μ), c'=c(μ+2νc).
These are ordinary t derivatives on smooth nonzero trajectory, not sign estimates. The full actual tangent derivatives are required; finite differences are not equivalent. The weighted absolute W and W_J costs ∫|W|ds/X, ∫|W_J|ds/X are finite from Sections 1–2 and ∫|μ|dt/X≤Z₀∫|Z'|/Z². No unweighted sign or monotonicity follows.

## 5. Precisely what is still open; do not confuse integrable weight with record exclusion

Already existing critical continuation route: define Ψ=log_+(UQ/Z₀^(1/3)), Ω={UQ>Z₀^(1/3)}. Exact Ψ'+2ν1Ω j=1Ω ZW_J. Since UQ≥Z^(1/3) by Gram, a uniform data-dependent upper bound on the **unweighted signed primitive** ∫₀ᵗ 1Ω W_J ds (or a sufficient genuine divergent record deficit in the original master ledger) would exclude M→∞, with j nonnegative used once. This remains open, not a proof by restating it. Our actual contribution bounds the full 1/X-weighted sector, including endpoint, record cost, and existing weighted viscosity, independently of hypothetical future maxima. The weight 1/X has finite mass against dlog X even if X diverges, so the weighted result cannot supply that unweighted upper bound. CORE independently constructs scalar blow-up-compatible clocks satisfying these weighted estimates; not a true NS solution and not a fixed-data singularity example. No claim global regularity; preserve all other unresolved pressure-regeneration sectors.

**GLOBAL REGULARITY — OPEN.**
