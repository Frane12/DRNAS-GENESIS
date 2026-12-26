# DRNAS YOYO — complementary sector B: material dynamics, moving interface and storage

Continuation of commit 114b1fd8ec47faf66d24f8f588c094016897d485. Scope: smooth, unforced, incompressible 3D NS on R³ (sufficient decay and integrability) or the fixed mean-free periodic simulation frame. Exact identities are continuum identities; numerical readout applies only to the same archived bandlimited N192 fields. No new unrelated trajectory. The cutoff depends on velocity in the chosen frame (not Galilean invariant under arbitrary constant boosts on T³); do not infer an invariant local vortex criterion from q alone.

## 1. Conventions and corrected comparison

E=||u||²/2, Z=||ω||²/2, P=<ω,Sω>, D=ν||∇ω||², H=P-D, E'=-2νZ, Z'=H. All spatial integrals use the common normalization. Assume E,Z>0; zero field gives no production. Let L=u×ω, r=|ω|, ξ=ω/r when r>0, c=curl ω=-Δu, μ=Z/E, w=c-μu, d0=2νZ²/E, h=L·w−ν|w|². Then H=∫h−d0. h is the specific signed density of this completed-square spectral ledger; it is not the unique local enstrophy equation (whose transport/diffusion flux differs). The moving-boundary term is reclassification of this signed ledger, not an independent transfer of kinetic energy. Sector q=|L|²/(Zr²), B={χ>0}, χ=|L|²−λZr²; A is its complement. At ω=0 define membership via χ, not division by r. Set H_B=∫_B h and C_B=H_B−d0. Previous −81.4% was C_B, not raw H_B. Both are tracked separately; the requested action is the stronger raw (H_B)_+²/Z³.

## 2. Material q on r>0

Write D_t=∂_t+u·∇. Exact NS laws:

    D_t u = −∇p + νΔu,
    D_t ω = Sω + νΔω.
    D_t ξ = (I−ξ⊗ξ)(Sξ+νΔω/r).

Set a=u·ξ, v=u−aξ. Since q=|v|²/Z and v·ξ=0,

    D_t q = 2/Z [v·(−∇p+νΔu) − a v·(Sξ+νΔω/r)] − (H/Z)q.

Pressure, direction/strain, viscosity and normalization are exact coupled terms. No sign assumed. Normalization is not physical dissipation. For nonsingular diagnostics at ω=0 work with χ, a polynomial in u,ω and Z.

With operator T=D_t−νΔ, define

    Q_L = −∇p×ω + u×Sω − 2ν∑_j ∂_j u×∂_j ω,
    T L = Q_L,
    T χ = Qχ = 2 L·Q_L − 2ν|∇L|² − λH r²
                    − 2λ Z ω·Sω + 2νλZ|∇ω|².

The chain/product identities retain the full mixed viscous term. In particular with α=ξ·Sξ and v=u−(u·ξ)ξ, the sum of the pressure and stretching terms in Qχ is exactly 2αχ−2r²v·(∇p+aSξ). Thus pure aligned stretching of the amplitude contributes 2αχ, which vanishes on the interface. The pressure and transverse rotation act in a joint term, rather than separable positive forcing. On r>0 put ζ=|v|²−λZ (χ=r²ζ). The same Qχ can be written as that joint term minus λHr², plus −2νζ|∇ω|²−2νr²|∇v|²−4νar²∑∂_j(log r)v·∂_jξ+4νr²∑(∂_j a)v·∂_jξ−2ν∇r²·∇ζ. The first two viscous terms are nonpositive inside B, but the remaining mixed terms need not be. This is another exact representation of the same ledger, not extra dissipation. Use the polynomial Qχ through nodal sets. The pressure is fixed by the same u through −Δp=tr((∇u)²).

## 3. Exact signed moving-sector budget

For regular χ=0 boundary with r>0, outward normal n_B=−∇χ/|∇χ|. The transport theorem and incompressibility give

    H_B' = ∫_B D_t h + ∫_{χ=0} h D_tχ / |∇χ|.

On q=λ, D_tχ=Zr²D_t q; the normal velocity relative to material transport is not zero. Both entries and exits may contribute either sign since h is signed.

For evaluating its full interior tangent, μ'=H/E+2νZ²/E². The material commutator [D_t,∂_j]f=−∂_j u·∇f implies

    T c = ∇Δp − (c·∇)u + 2∑_j(∂_j u·∇)∂_j u,
    T w = Q_w = T c + μ∇p − μ' u,
    T h = Q_h = w·Q_L + (L−2νw)·Q_w − 2ν∇L:∇w + 2ν²|∇w|².

In particular the above moving-domain law can also be expressed as ∫_B Q_h plus boundary flux [h(νΔχ+Qχ)−ν∇h·∇χ]/|∇χ|. The gradient of h is not assumed to vanish.

For degenerate levels one uses smooth step functions and weak/coarea limits, not division by zero. For any smooth gate W(χ), exact integrated law is

    d/dt ∫Wh = ∫ W D_t h + ∫ h W' D_tχ
             = ∫[W Q_h + h W' Qχ − 2ν W'∇χ·∇h − ν h W''|∇χ|²].

The numerical diagnostic uses the one-sided cubic gate of (q−λ)/ε on nonzero r (values 0 for q≤λ, 1 for q≥λ+ε). This is a sampled approximation to a regular boundary, not a rigorous convergence/error certificate at nodal/degenerate sets. The exact weak identity can always use χ instead.

C_B'=H_B'−d0', where d0'=d0(2H/Z+2νZ/E). For comparison, the actual enstrophy in B satisfies d/dt ∫_B r²/2 = ∫_B (ω·Sω−ν|∇ω|²) + ν∫_{∂B} ∂_n(r²/2) + ∫_{χ=0}(r²/2)D_tχ/|∇χ|. Do not equate its material/viscous transport with the h-ledger transfer or add either as a second payment.

## 4. A nonnegative storage with exact nonpositive boundary diffusion

Choose a real physical stock S_B=Z⁻²∫χ_+ = Z⁻²∫_B (|L|²−λ Zr²), independent of the requested action. It vanishes continuously at the moving interface, so material crossing does not create an extra positive boundary term in its derivative. Convex truncation of χ gives

    S_B' + 2H S_B/Z + ν Z⁻² 𝔅 = Z⁻²∫_B Qχ,
    𝔅 = ∫_{χ=0}|∇χ| ≥0

at regular levels, or nonnegative distributional diffusion defect obtained by smooth convex approximations in general. This exact negative diffusion boundary term is distinct from the generally signed boundary transfer for H_B.

To relate this stock to the requested action without introducing assumptions, put z_B=∫_B r²/(2Z)∈[0,1]. Completing the same square as the prior signed balance gives

    H_B/Z²=(S_B+2λ z_B)/(4ν) − (ν/Z²)∫_B|w−L/(2ν)|².

Thus A_B=(H_B)_+²/Z³ ≤ Z(S_B+2λ)²/(16ν²)
    ≤ Z S_B²/(8ν²) + λ² Z/(2ν²).

Define the nonnegative storage 𝓕 = E S_B²/(16ν³). The energy identity gives

    𝓕' + A_B ≤ (E S_B/(8ν³)) S_B' + λ²Z/(2ν²).

The same exact inequality after substituting the material stock balance is

    𝓕' + A_B + (E S_B/(8ν² Z²))𝔅
       + E S_B² H/(4ν³ Z)
      ≤ (E S_B/(8ν³ Z²))∫_B Qχ + λ² Z/(2ν²).

Additionally, for every fixed K0≥0 the set of times I0={S_B≤K0} has a completely closed raw-B action, even with arbitrarily large individual q and arbitrarily many disconnected intervals: ∫_{I0} A_B ≤ (K0+2λ)² E(0)/(32ν³). This uses the pointwise square bound and the energy clock; no assumption that I0 covers all times. It differs from merely bounding q itself: the vorticity-weighted excess can be limited even when q has extreme local values. At the observed three N192 checkpoints S_B<.025; no inference between snapshots or in the future. High-stock times not controlled by this part remain open.

This is an independently constructed nonnegative storage and an exact signed inequality. The boundary contribution has the favorable sign; the H term is favorable only when H≥0. The whole target 𝓕'+A_B≤CZ is **not established**. One must pay positive coupled recharges, not assert monotonicity of S_B: integrating yields

    ∫ A_B ≤ 𝓕(0)+λ² E(0)/(4ν³)
             + ∫ (E S_B/(8ν³))(S_B')_+ .

The last positive recharge clock remains open. On intervals with S_B'≤0 the original action is bounded by the loss of the same stock plus the finite energy clock; summing its drops through arbitrary refills without controlling the refills is invalid. No derivative/correction was defined as a negative integral of the unknown remainder.

Energy and dissipation each enter only their original balance. The square identity partitions D=d0+ν∫_A|w|²+ν∫_B|w|²; never add a new independent copy of the original HH or angular reserve. The bound could be combined with the previously bounded H_A via the L² triangle inequality; additive constants using the same energy bound are not separate physical payments. No claimed direct closure of the previous K/B tensor HH remainder.

## 5. Scaling obstruction to a naive closure

A bound on S_B from standard instantaneous interpolation alone is insufficient: ||L||² ≤ ||u||₆² ||ω||₃² ≤ C Z^{3/2}(D/ν)^{1/2}, so S_B² Z ≤ C D/ν. The original energy law controls ∫Z, not ∫D. Even discarding the pressure term would not close this estimate. The previously normalized fourth moment alone does not solve the gap: ||u||₄² ≤ C E^{1/4} Z^{3/4} implies S_B≤C E^{1/4} Z^{-5/4}√V; a uniform M^{-35/16}√V bound at records M≈Z still leaves growth M^{15/16}. These are obstacles to these particular estimates, not counterexamples to global regularity. Retain the joint signed Qχ and the interface flux, rather than inventing a new sufficient-lemma label as if proved.

## 6. Existing N192 data audit

Artifacts 17702893227 (t=2), 17707821060 (t=2.4), 17714015929 (t=2.8) independently SHA verified; no post-gate checkpoint analyzed. audit.py reconstructs velocity, vorticity, curl-vorticity and full Leray-projected quadratic tangent from the original N192 Fourier modes, with no truncation of the full instantaneous PDE nonlinear tangent (quadratic support ±126, pads >252). The optional projected mode is a separate Galerkin-tangent sensitivity check; it is not the full PDE. Normalizations equal prior archive. Numerical q regularization is a one-sided transition layer of width ε; values at q exactly equal to cutoff have no derivative for this gate. At ω=0 q is set 0 for diagnostic sampling only; analytic definition uses χ.

The reconstructed full material vorticity law D_tω=Sω+νΔω and q material decomposition are checked against independent Eulerian tangent plus advection. No temporal integration of boundary terms is inferred from individual snapshots. Numerical readout is not a theorem about the subsequent full PDE solution. The prior 288 padding reconstruction gave endpoints raw H_B≈0.31731→0.25339 (only ~20.1% decrease), d0≈.08118→.20946, so C_B≈.23612→.04393. About 67% of total C_B drop comes from the increased baseline debit, about 33% from actual signed B drop. No double-counting or conflation with the record normalizer.

### Native tangent results (ε=.05 one-sided q layer)

| t | quadrature | H_B (sharp sampled) | C_B (sharp sampled) | S_B | S_B' | smoothed interior | smoothed boundary | pressure part of boundary | smoothed H_B' |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|2.0|254³|.316990|.235807|.016298|+.009312|−.118073|+.373352|+.521865|+.255279|
|2.4|254³|.320915|.190258|.016830|+.019666|−1.166026|+.992501|+1.007933|−.173525|
|2.8|254³|.252101|.042642|.024310|−.014383|−3.903605|+3.868027|+3.669079|−.035578|
|2.8|288³|.253394|.043934|.024308|−.014809|−3.901876|+3.791799|+3.437323|−.110077|

Polynomial material vorticity L² residual ≤2.3e−13, qdot split masked L² residual ≤1.4e−14. Raw H_B is not monotonically decreasing across the snapshots (slightly higher at 2.4 than at 2). The volume fraction of B falls from 1.0462% to .689%, while its vorticity-weighted excess S_B increases. At t2 and t2.4 S_B' is positive even though the signed H_B can decrease; at t2.8 S_B' is negative on both grids. The concrete independent storage has real recharge; monotonicity would be false on these reconstructed fields. For ν=.00265 the candidate 𝓕'+A_B divided by Z is approximately +175.65, +302.94, −265.27 at 254; these are sampled values, not a constant C for general data.

The large opposite signed interior/boundary contributions survive quadrature refinement. The near-cancelling *net* derivative of raw H_B is not resolved uniformly: at t2.8 ε=.025 the 254 tangent gives −.12086 while 288 gives +.21281. The complement derivative C_B'=H_B'−d0' is negative on the tested five widths at both grids, but at the fine narrow layer the margin is only .01586. No sharp-interface derivative sign is certified. A finer quadrature here just evaluates the same bandlimited field, not a new independent DNS.

At t2.8, 288 and ε=.05, four material signed crossing components are positive h entering +2.06276, positive h leaving −1.11507, negative h entering −.56852, and negative h leaving +3.41263. These sum +3.79180. Thus the positive net boundary term is **not all fresh positive production**; removal of negative h from the selected sector is a major contributor. This distinction matters physically, and also distinguishes reclassification from local fluid energy flux. Pressure contributes the largest positive component of q-driven signed transport, while normalization contributes a negative component. No simple universal sign follows.

Reproduction: python audit.py <verified-anchor.npz> <sha256> 254 [full]. The streamed version reduces peak memory; audit_original.py contains the equivalent less-memory-efficient readout used for the initial 254 runs (minor extra diagnostics were added between the runs). A 288 initial attempt exceeded local memory and was repeated with streaming, same checkpoint only, which completed. No temporal integration of the measured interface terms, no extrapolated post-gate result, no global regularity claim. N256 actual continuation from the eligible t2.8 checkpoint is the separate ongoing run 51536744375 (pinned commit 46cbcc85acca12e68680a12ecdd5be493dcc926d).
