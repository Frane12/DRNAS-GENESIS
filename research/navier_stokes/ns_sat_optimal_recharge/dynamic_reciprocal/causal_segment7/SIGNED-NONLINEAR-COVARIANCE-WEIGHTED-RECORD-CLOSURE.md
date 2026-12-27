# Signed nonlinear covariance dynamics and uniform weighted record production
26 Dec 2026. **Exact correlation law, oriented-square identity, genuine weighted cumulative closure, and full NS adverse witnesses. Unweighted regularity remains OPEN.** Same full unforced 3D R³ NS trajectory, smooth solenoidal H^s data sufficient for all stated differentiations, ν>0. E=||u||₂²/2, Z=||∇u||₂², A=||Δu||₂², B=||∇Δu||₂², M=max previously attained Z, a=A/M². Use full Leray nonlinearity N=−𝓟(u·∇u)=𝓟(u×ω). Previous exact moment identities and invariant normalized clocks are in 6fea347b…. No new expenditure from original ¾D3. Nonzero flow; if zero, trivial. All calculus local on smooth prefixes and constants for known clocks uniform up to any potential T*. 

## 1. DOKAZANO: exact actual correlation and all degeneracies
Let L=−Δ, m=A/Z, q=Lu−m u, n=∇N, r=∇q, w=∇u; scalar covariance K=⟨n,r⟩ in full R³ L² Frobenius inner product. Then
 ⟨r,w⟩=A−mZ=0, ||r||₂²=B−A²/Z=A V, V=B/A−A/Z≥0.
 C_N=G_A/A−P/Z=K/A,
 P=⟨∇N,∇u⟩, G_A=⟨∇N,∇Lu⟩.
Here Z′=2P−2νA and A′=2G_A−2νB, hence m′=2m(C_N−νV). On nondegenerate open sets denote F=||n||₂, G=||r||₂ and
 χ=K/(FG)∈[−1,1].
This is actual signed correlation of two global fields, not positive local part or phase-only diagnostic. At F=0 or G=0 K=0, use χ=0 as a diagnostic convention ONLY; do not differentiate χ across these sets. Nonzero R³ field cannot have V=0 by strict Fourier Cauchy (support sphere measure zero); uniform positive gap not implied. Periodic fields can have V=0, so formulas below keep undivided covariance as primary.
 
## 2. DOKAZANO: full time law preserving pressure projection, mixed nonlinear viscosity and centering
Define bilinear ℒ(v,w)=−𝓟(v·∇w), so N=ℒ(u,u), u_t=N−νLu. Differentiate and use
 Lℒ(u,u)=ℒ(Lu,u)+ℒ(u,Lu)−2Σ_i ℒ(∂_iu,∂_iu).
Then
 N_t=−νLN+ℒ(N,u)+ℒ(u,N)−2νΣ_iℒ(∂_iu,∂_iu).
Define J=∇[ℒ(N,u)+ℒ(u,N)−2νΣ_iℒ(∂_iu,∂_iu)]. Full Leray in every term; last mixed viscous commutator is signed, not dissipation. Exactly
 n_t=−νLn+J,
 r_t=−νLr+(L−m)n−m′w.
The centering term is necessary; no independent scalar forcing. Derivative q_t=(L−m)u_t−m′u, L commutes with gradient. All pressure effects remain in N and its differentiated projections. These are Eulerian time derivatives of GLOBAL inner products, equivalent to material evolution after integration and transport terms; do not interpret as local material pointwise alignment.
 
Undivided triplet equations:
 K′=−2ν⟨∇n,∇r⟩+⟨J,r⟩+⟨n,(L−m)n⟩−m′P,
 (F²)′=−2ν||∇n||₂²+2⟨n,J⟩,
 (G²)′=−2ν||∇r||₂²+2⟨r,(L−m)n⟩.
Center movement in G² cancels exactly because ⟨r,w⟩=0; it does not cancel in K. These identities remain defined at F=0 or G=0. For nondegenerate places, let n_hat=n/F, r_hat=r/G. The exact normalized angle derivative is
 χ′=⟨n_t,r_hat−χ n_hat⟩/F + ⟨r_t,n_hat−χ r_hat⟩/G.
Substitute:
 χ′=−2ν⟨∇n,∇r⟩/(FG)
      +νχ(||∇n||²/F²+||∇r||²/G²)
      +⟨J,r⟩/(FG)−χ⟨J,n⟩/F²
      +⟨n,(L−m)n⟩/(FG)−χ⟨r,(L−m)n⟩/G²
      −m′P/(FG).
Every term signed. No fixed sign for angle diffusion, nonlinear direction, frequency recentering or total χ′. At a differentiable time with χ=±1 both projected angular vectors vanish; no uniform rate of departure. Because normalization can degenerate, do not infer bounded χ′ from the undivided system; use the triplet for limits.
 
## 3. DOKAZANO: oriented exact viscous square and stable form
With χ_+=max(χ,0), χ_−=max(−χ,0), exact signed completion
 C_N−νV = (χ FG−νG²)/A
 = χ_+² F²/(4νA) − (ν/A)(G−χ_+F/(2ν))² − χ_− FG/A.
Hence **C_N−νV ≤ Rχ=χ_+²||∇N||₂²/(4νA)**, even by zero convention. The exact opposing-square and negative-angle terms are kept BEFORE any estimates. They are parts of the SAME normalized variance account, not additional reserves. This confirms requested inequality without imposing favorable alignment. At F or G→0 the original K−νG² has no quotient degeneration, although χ may not converge. For an explicitly division-safe upper bound with arbitrary ε>0 in units G²,
 C_N−νV≤ (K_+)²/[4ν A(G²+ε)] +ν ε/A,
 by completing with G²+ε, retaining additive error; no unproved continuity of a normalized quotient. If taking ε→0 use the actual pointwise convention or prove integrated error, not automatic interchange with a singular horizon.
 
## 4. DOKAZANO: full same-history covariance upper and NEW WEIGHTED cumulative closure
Use invariant dimensionless variables x=Z/M∈(0,1], H=H_inv=ν⁴A/(M²Z), v=BZ/A²−1≥0, W=Hv (normalized spectral variance, NOT previous two-point W), X=M/M0, dτ=(M²/ν³)dt. Thus νVdt=W dτ. Both NS similarities preserve all these. Exact known invariant clock
 D=∫₀ᵗ X^-1 x(1+H)dτ = (Z0/ν³)∫₀ᵗ (Z+ν⁴a)ds
 ≤ Ê0+C_a, Ê0=E0Z0/ν⁴, C_a≤1+(4/9)Ê0 (6fea347b…). This is not a bound for unweighted ∫A or ∫W.
 Exact full Leray L² contraction and product rule gave
 F≤K6[Z^{1/4} A^{3/4}+Z^{1/2} A^{1/4} B^{1/4}], K6=C6^{3/2}, C6≤2/√3.
 The covariance estimate (retain exact K separately) becomes
 |C_N|/(dτ/dt)≤K6 H^{3/4}√x√v[1+(1+v)^{1/4}]
 ≤2K6 H^{1/4}√x W^{1/2}+K6√x W^{3/4}.
Young for 0<ε<1 gives ≤εW+(2K6²/ε) H^{1/2}x+(27K6⁴/(32ε³))x². Since √H≤(1+H)/2 and x≤1, residual weighted by X^-1 is integrable using D. In particular with C_ε fixed explicit via coefficients,
 ∫₀ᵗ X^-1 1Ω (C_N−νV) ds + (1−ε)∫Ω W X^-1 dτ ≤C_ε D.
Here Ω={Q_rec>κ}, Q_rec=2E0A/(MZ), 0<κ<1, exactly the all-record owner from prior proof; Φ=log_+(Q_rec/κ).
From same original all-record law Φ′+2ν1ΩV+(log X)′=2 1Ω C_N, multiply by actual 1/X and integrate:
 **Φ(t)/X(t)+2ν∫Ω V/X ds+∫₀ᵗ (1+Φ)/X dlog X
    =Φ(0)+2∫Ω C_N/X ds.**
Proof product rule d(Φ/X)=dΦ/X−Φ dX/X², X locally AC nondecreasing. All record terms positive; ∫(1/X)dlog X=1−1/X(t). Thus
 Φ(t)/X +∫Φ dX/X² +(1−1/X(t)) +2(1−ε)∫Ω W/X dτ ≤Φ(0)+2C_ε D.
This is **genuine uniform weighted cumulative closure** of the same-record covariance+variance ledger for arbitrarily many reactivations. No count dependence, no assumed χ loss, no extra D3. The normalized viscosity term is retained once in this separate exact moment ledger, never spent as a new independent physical D3 budget.
 
### Uniform weighted oriented production itself
Square the F bound using (a+b)²≤2(a²+b²). Then
 Rχ/(dτ/dt) ≤(K6²/2) χ_+² x√H[1+√(1+v)]
 ≤(K6²/2)(2x√H+x√W).
 First term ∫Ω x√H/X≤D/2. Second ≤[∫Ω x²/X]^{1/2}[∫Ω W/X]^{1/2}≤√(D·C_var), C_var=(Φ0+2C_ε D)/(2(1−ε)) from same weighted ledger. Hence
 **sup_t ∫₀ᵗ 1Ω χ_+²||∇N||₂²/(4ν A X) ds <∞.**
No uniform bound on F, G, χ′ or χ assumed. The actual directional square preserved and controlled, even allowing χ arbitrarily close to 1. Moreover C_N^+≤νV+Rχ, hence ∫Ω C_N^+/X finite. Weighted signed primitive ∫Ω C_N/X bounded below by −Φ(0)/2 by exact identity, so also ∫Ω C_N^−/X finite. Thus weighted ABSOLUTE action on Ω is uniformly bounded. This is an upper result, not only a necessary lower price. It makes no claim for the complement of Ω and never reuses any old ¾D3 fraction.
 
### Logarithmic weight precise interpretation, unweighted gap is real
Define X=M/M0 (actual running record ratio), dlog X=dX/X. The log weight is already in the ORIGINAL invariant record term. Multiplying its rate again by 1/X pays only 1−1/X, bounded even as X→∞; Φ/X also not coercive. Unweighted exact law requires upper bound ∫Ω C_N, or equivalently selected net C_N−νV; previous weighted convergence cannot be called proof of it. One may define positive enlarged record X_κ=X e^Φ≥X, then exact (log X_κ)′=2 1Ω(C_N−νV). Here 1/X_κ is precisely the logarithmic derivative of its unweighted rate, not permission to insert an additional record denominator into the original C_N. Both formal interpretations retain true signed physics. Repeated dyadic records have 1/X-weighted cost summable; no contradiction. The previous admissible scalar m=(T−t)^−α,1/2<α<1, with constant H>0 and v>0 has ∫X^-1 W dτ ∼∫m dt finite and unweighted ∫W dτ∼∫m² dt divergent; consistent with these equations and estimates but NOT a constructed full NS trajectory. An actual upper bridge using coupled phase/triad evolution or a proof of additional suppression needed. No claim global regularity, no renaming open source as closed.
 
## 5. CORE adverse actual fields and one-history variance construction
Independent audit c2002103… constructs periodic full solenoidal 2D3C velocity U=(0,sin x,sin y), equal |k|²=1 modes, N0=−sin x cos y e3 only |k|²=2. At t=0 exact q=0 (periodic variance degeneracy), m=1, C_N=V=0, m′=0. Actual unforced evolution has r_t(0)=(L−1)n0=n0 by §2 because r=0, so r(t)=t n0+O(t²), n(t)=n0+O(t), χ(t)→+1 as t↓0, V∼t²||n0||²/A0 and C_N∼t||n0||²/A0. This is true evolution from zero variance, not arbitrary fields patched together. Positive alignment can coexist with production of true dissipative gradients; no uniform mandatory correlation loss.
 For uε=U+εN0, ε>0, N=N0+εN1 where N1=−sin²x sin y e3, using periodic volume means:
 Z=1+ε²/2,A=1+ε²,B=1+2ε²,F²=1/2+7ε²/16,G²=ε²/(2Z), K=ε(4+ε²)/(8Z),
 χ=(4+ε²)/√[(2+ε²)(8+7ε²)]→1 as ε↓0, P=ε/4.
 For ν<ε/[4(1+ε²)], Z′>0 simultaneously with χ arbitrarily close to 1. At ε=1/100 χ²=1600080001/1600220007. χ′ can also be positive on actual local smooth path (CORE separate large-ν witness: heat contribution −νε χ_ε>0 since χ_ε<0, while nonlinear directional derivative finite); this latter does not claim simultaneous record growth. For ν=O(ε) small, r=ε n0+O(ε²), r_t=n0+O(ε), A=A0+O(ε²), A′ bounded, so V′=2ε||n0||²/A0+O(ε²)>0 with near maximal positive χ and Z′>0. By continuity such strict signs persist on a short interval of SAME smooth trajectory. None asserts indefinite maintenance.
 Periodic examples are mechanism tests, not finite energy R³. CORE independent note supplies compact R³ localization via solenoidal vector potentials with flat interior and transition layers of relative volume →0, L²/H^m control of product and full Leray pressure projection, preserving strict positive near-1 χ, strict record growth or strict angle derivative as scoped. At exact nonzero R³ variance, equality χ=±1 impossible: would imply n=c r, then N=c q as both L², contradict ⟨N,u⟩=0 and ⟨q,u⟩=Z−2EA/Z<0 by strict Fourier Cauchy. No uniform gap because localized family approaches χ=1. These are distinct admissible fields or short single histories, not fixed-data cumulative counterexamples.
 
## 6. NEMESIS actual-field audit and status
Actual read-only χ audit 51943624902 SUCCESS 10/10, 40 full-field checkpoints archived 06668e710112401b8df23f29e0876c68fba8ba10. 38 positive net, 2 negative (blind02/04 t0); variance identity max abs1.07e−14, signed half-log frequency identity6.66e−16, Leray divergence1.80e−16. Axial original+N192 χ rises .23297→.56395 (t=.20), then declines .219958 at .66825, while C_N .160784→1.972876, νV .00023251→.04455153, net .160551→1.928325, F² 28.039→137.796 and G² 3.18248→3399.70. Thus declining χ alone not cumulative brake. Q_rec from sampled lower M 1.155→3.595; weighted Rχ diagnostic 27.796 at t0, 142.247 at .2, 16.3196 late, not certified continuum record costs. Expansion net1.9320→1.98423, record abstained. Blind later net positive, initial approximately−.0099. Full generated Fourier modes retained, true centered r, native projected derivative separately, sample lower record M separate from actual continuous M. Own replay accepted-step record lane 51943712491 requires full contiguous prefix and hash-matched checkpoints, actual max over discrete steps only. Current full R³ actual owner remains not reconstructed from periodic paths. Exact angle law and weighted closure above independent of numerical observations. Full vs Galerkin derivatives not interchangeable. No global proof from finite SAT or DNS.
 
Independent CORE c2002103951e427cd4f5b656f942820483f384f4 validated angle law, strong actual χ witnesses and localization, weighted closure and constants; companion exact algebra checks only. Original ¾D3 untouched.