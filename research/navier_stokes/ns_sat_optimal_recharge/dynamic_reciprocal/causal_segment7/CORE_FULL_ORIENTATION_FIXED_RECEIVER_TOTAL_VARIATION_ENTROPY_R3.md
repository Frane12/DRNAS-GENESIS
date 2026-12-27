# CORE: actual full orientation coefficient, convex vorticity entropy, and fixed/slow receiving-scale variation

**DOKAZANO, one fixed full NS history.** For any fixed positive regularizer a and fixed Fourier receiver cutoff K, the associated low-derivative geometry store has finite total variation uniformly to a hypothetical finite smooth lifespan endpoint, even when its orientation tensor uses the *full unfiltered vorticity*. Thus arbitrarily many overlapping regenerations of that bounded-frequency geometric store cannot cause divergent total amplitude. This does not control the original unweighted high-receiver F_j or low/high mixed terms. A weaker normalized moving-cutoff extension is also given, with explicit cutoff-history terms (no assumed monotone physical frequencies). No new J_E/A or protected ¾D3 is spent.

## 1. Orientation matrix and exact convex entropy price

Write U=||u||²,Z=||ω||², A_mat=∇u, S=sym A_mat, ω=curl u, q=Sω, L=−Δ, D_t=∂t+u·∇. Work on any smooth prefix of a fixed unforced R³ solution at ν>0, with finite smooth initial norms; all estimates below uniform in endpoint t<T* on a finite horizon T*. Energy identity U′=−2νZ gives ∫Z≤U0/(2ν). Fix a>0 (the regularizer a_*). Define
`M_a(w)=w⊗w/(|w|²+a),quad A_a(w)=I−M_a(w),quad Φ_a(w)=√(|w|²+a)−√a.`
Here A_a is the orientation matrix (not velocity gradient); 0≤A_a≤I in operator norm. The full requested F_1 is exactly `Σ_i ∂iω·A_a(ω)∂iω`; F_2 analog includes ordered Hessian derivatives with cross multiplicities.

Convex Hessian:
`D²Φ_a(w)[v,v] = |v|²/√(|w|²+a)−(w·v)²/(|w|²+a)^(3/2)=v·A_a(w)v/√(|w|²+a).`
Since (D_t−νΔ)ω=q, chain rule gives the actual scalar material entropy equation
`(D_t−νΔ)Φ_a(ω)=DΦ_a(ω)·q−νΣ_i D²Φ_a(ω)[∂iω,∂iω].`
The source absolute value is ≤|S||ω| since DΦ_a=w/√(|w|²+a), |q|≤|S||ω|. Spatial Cauchy and ||S||₂≤||∇u||₂=√Z give ∫|DΦ·q|≤Z. On each smooth prefix, Φ_a≤R/(2√a), so integrable; cutoff integration of incompressible transport and diffusion is valid (bounded smooth u on prefix and Φ integrable; diffusion moved to compact cutoff derivatives, limits by dominated convergence). Consequently exact integrated signed entropy identity yields the **full all-scale real weighted orientation price**
`∫Φ_a(ω(t)) + ν∫_0^t ∫ F_1(ω)/√(|ω|²+a) ≤ ∫Φ_a(ω0)+∫_0^t Z
≤ Z0/(2√a)+U0/(2ν)=:B_a.`
No separate bound assumed on amplitude ω or its orientation, no division by zero. This uses the existing finite energy clock for a new direct weighted consequence, not borrowing a reserved high derivative square. It is not the unweighted F_1 estimate.

## 2. Exact Hessian domination for full orientation coefficient

Let r=|w|>0,n=w/r, v=b n+c with c·n=0,t=r²+a. (Here t is algebraic temporary denominator, not time.) Differentiating M_a twice along v:
`D² M_a(w)[v,v] = 2a(a−3r²)b²/t³ n⊗n − 2r²|c|²/t² n⊗n +2 c⊗c/t + 2b(a−r²)/t² (n⊗c+c⊗n).`
This follows by direct product differentiation of w⊗w/t and is exact. Meanwhile D²Φ=a b²/t^(3/2)+|c|²/√t. The first coefficient in norm is ≤6a b²/t²≤(6/√a) a b²/t^(3/2). The two c² terms have sum Frobenius norm≤4|c|²/t≤(4/√a)|c|²/√t. The mixed Frobenius term ≤2√2|b||c|/t≤(√2/√a)D²Φ by AM-GM. Thus
`||D² A_a(w)[v,v]||_F≤(8/√a) D²Φ_a(w)[v,v]`
uniformly r≥0, including r=0 by continuity (there D²M=2v⊗v/a). No hidden large-amplitude or small-angle restriction. Also
`||DA_a(w)[v]||_F ≤4r|v|/(r²+a),quad ||DA_a(ω)[q]||_F≤4|S|.`
The exact matrix material equation componentwise is
`(D_t−νΔ)A_a(ω)=DA_a(ω)[q]−νΣ_i D²A_a(ω)[∂iω,∂iω].`
Its potentially indefinite diffusion term is now absolutely summable in space-time by §1, even though high-frequency orientation may be arbitrary.

## 3. Fixed receiving band geometry using the **full** orientation

Let P_K be Fourier projection onto |k|≤K (or smooth cutoff bounded [0,1] with support |k|≤2K). For j=1,2 define T=∇^j P_K ω as tuple of all ordered j derivatives and the actual partial store
`B_j(K,t)=Σ_α ∫ T_α·A_a(ω) T_α.`
Crucially the matrix uses actual full ω, not projected ω_K. Hence it captures all orientation changes (even high frequency) experienced by bounded-frequency derivative receivers. This is a genuine piece of geometry, not an artificial low-only direction.

Differentiation and exact product rule, moving incompressible transport off A and twice moving diffusion onto T⊗T, give full signed expression
`B_j′=2∫(A_a T):∂t T +2∫(A_a T):(u·∇T)+∫Σ T_α·DA_a[q] T_α +ν∫A_a:Δ(Σ T_α⊗T_α)−ν∫Σ_{α,i} T_α·D²A_a[∂iω,∂iω] T_α.`
This is ordinary Eulerian derivative at fixed K. For a smooth time-dependent cutoff use actual T_t including its derivative, no boundary omitted. On smooth prefixes all derivatives and integrations legitimate by H^m and cutoffs; A bounded and T with all derivatives L² so integration by parts via limit causes no boundary terms. The final indefinite coefficient term is bounded in absolute by `(8/√a)||T||∞² ν∫D²Φ[∇ω,∇ω]`. Other terms satisfy
`|B_j′| ≤ 2||T||₂||T_t||₂ +2√U ||T||₂||∇T||∞ +4√Z ||T||₂||T||∞ +2ν(||∇T||₂²+||T||₂||ΔT||₂) +(8/√a)||T||∞² ν∫D²Φ[∇ω,∇ω].`
Here tuple norms Euclidean; Hölder ||T||₄²≤||T||₂||T||∞ used. ||S||₂≤√Z. The diffusion integration used operator bound A≤I directly on T products, so constant2 suffices.

Explicit scalar Fourier constants: unitary transform and support |k|≤2K, for integer m≥0 let
`C_m=(2π)^−3/2 √[4π 2^(2m+3)/(2m+3)].`
Then ||∇^m P_K ω||∞≤C_m K^(m+3/2)√Z and also ≤C_{m+1}K^(m+5/2)√U; ||∇^m P_K ω||₂≤(2K)^m√Z or ≤(2K)^(m+1)√U. These follow from Fourier Cauchy, summing ordered derivative components (symbol norm |k|^m). The actual nonlinear source obeys |Nhat(k)|≤c_F |k| U with c_F=(2π)^−3/2/2 from projection of u(u·n) and |Π_n u||u·n|≤|u|²/2. Hence for fixed cutoff
`||T_t||₂ ≤ c_F√[4π 2^(2j+7)/(2j+7)] K^(j+7/2) U +ν(2K)^(j+3)√U.`
All constants are finite and depend only on K,j,ν as shown. No high-frequency u norm or bounded pressure needed; low Fourier dynamics is the actual full nonlinear Duhamel source, coupling all modes.

Substitute these √U bounds for T and T_t in the variation estimate, with U≤U0, ∫_0^T√Z≤√(T U0/(2ν)) and entropy budget B_a. Every term integrates to finite constant depending only on U0,Z0,ν,T,a,K,j. Thus
`TV_[0,t] B_j(K,.)=∫_0^t |B_j′| ≤ C(U0,Z0,ν,T,a,K,j),quad t<T*.`
This is actual same-fluid bounded-frequency regeneration control with full orientation and arbitrary overlapping, nested, incomplete or infinite numbers of sign changes. Finite total variation does not forbid infinitely many tiny crossings; it controls their total magnitude. It does not assume donor rate monotone or independently reset any modes.

## 4. Optional moving receiver selector with explicit history cost

Now choose (do not assume physical frequencies obey) a smooth low-pass multiplier φ(k/K(t)) with φ∈C∞_c, 0≤φ≤1, support |ξ|≤2 and bounded derivative, and cutoff K(t)≥K0>0 absolutely continuous. Let M(t)=max_{τ≤t} Z(τ)>0 running full enstrophy maximum for nonzero initial data M0>0. M is locally AC and nondecreasing. All formulae valid on prefixes where K AC. Let `C_φ=||ξ·∇φ(ξ)||∞`. At a.e. time the additional cutoff derivative in T_t has norm
`||∇^j (∂t P_K)ω||₂≤C_φ |K′|/K (2K)^j√Z.`
No assumption that moving cutoff cost disappears.

Use the defined normalized selector storage
`s_j(t)=B_j(K(t),t)/[M(t) K(t)^(2j+3)].`
This is *not* the original unweighted F_j or even F_j/Z; its explicit extra K power is the Bernstein volume/derivative allocation needed below. Let w=1/[M K^(2j+3)]. In the variation estimate use √Z Fourier bounds for T, gradient, and Laplacian. Contributions to w|B_j′| are bounded up to explicit constants from §3 by:
- nonlinear Fourier T_t: C K^(1/2) U √Z/M;
- viscous T_t and paired Δ transfer: Cν Z/(MK)≤Cν/K;
- transport: C√U K^(-1/2) Z/M≤C√U/√K;
- DA[q]: C√Z K^(-3/2) Z/M≤C√Z/K^(3/2);
- orientation Hessian diffusion: (8/√a) C_j² (Z/M) ν∫D²Φ≤constant times the already finite entropy density;
- actual moving-cutoff derivative: C |K′|/K⁴ · Z/M≤C |K′|/K⁴.
The nonlinear Fourier bound uses ||T_t,nonlinear||₂ from §3 retaining K^(j+7/2) U, times ||T||₂≤(2K)^j√Z. In particular if chosen K(t)≤C_K M(t), then K^.5 √Z/M≤√C_K so that term is integrable by U≤U0 and finite time. This is a sufficient choice of selector, not physical upper bound on all modes.

Finally product derivative s_j′=w B_j′+w′ B_j includes storage-weight variation. Since B_j≤||(∇^j P_K)ω||²≤(2K)^(2j+2)U0,
`|w′|B_j≤2^(2j+2) U0 [ M′/(M² K)+(2j+3)|K′|/(M K²)].`
The M′ term integrates finitely on every positive M0 because M nondecreasing. For a **chosen nondecreasing** cutoff K (e.g. K0 times suitable power of M/M0 with exponent ≤1), both |K′|/K⁴ and |K′|/K² integrals finite by elementary endpoint telescopes, regardless of record count or unbounded M. Hence TV_[0,t] s_j≤finite constant uniform t<T*. For arbitrary nonmonotone AC K, retain explicit two positive history costs `∫|K′|/K⁴` and `∫|K′|/(M K²)`; they may diverge and cannot silently be discarded. This normalized moving-selector result covers arbitrary order of actual fluid events and only assumes monotonicity of the **defined allocation cutoff**, not of the fluid, geometric source or modal spectrum.

## 5. Remaining obstruction and budget scope

The full F_j(ω)=∫(T_L+T_H)·A_a(full ω)(T_L+T_H) includes high derivative store and mixed cross term 2∫T_L·A_a T_H. A_a is nonnegative, so individual stores are nonnegative, but the cross term is signed and cannot be omitted from an ownership identity or automatically charged to the bounded low store. This proof controls the low receiver's complete orientation modulation, not the remaining high derivative and mixed terms.

The all-scale entropy price ν∫F_1/√(R+a) is genuine; removing the amplitude weight in the high-density sector or obtaining F_2 cumulative control from it is not shown. Likewise the moving s_j estimate does not remove its explicit M,K normalization. These are exact narrowing of bounded/slow receiving geometry, not a purported equivalent replacement open lemma or global continuation proof. The actual slowly fed high modes may regenerate repeatedly as in previous CORE witnesses; their unrestricted high-scale signed feedback through one fluid remains OPEN.

The entropy is derived directly from original kinetic energy clock ∫Z, not charged against J_E/A or reserved ¾D3. If combining its uses in one quantitative ledger, keep the same entropy budget with all constants, rather than subtracting the same dissipation twice as separate coercive reserves.
