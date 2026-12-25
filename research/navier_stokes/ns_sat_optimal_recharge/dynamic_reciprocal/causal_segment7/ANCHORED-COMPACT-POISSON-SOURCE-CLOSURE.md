# Anchored compact Poisson-source closure in the actual critical pressure remainder

25 Dec 2026. **A new uniformly integrable part of the actual unweighted concentrated near Poisson pressure source**, compatible with the original high-input and still-open receiving projections. This is a pressure-source-radius decomposition, not a change of trajectory or a new pair-distance stock. No new debit to D3, Q_ext, or the pair-action budget. The remaining near pressure and other R_rem components are still open.

## 1. Why a simple truncated anchored kernel would be incorrect
Work on one smooth unforced solenoidal R³ NS trajectory prior to a possible finite singular time. Use E=||u||₂²/2, Z=||∇u||₂², Q=max_{s≤t} Z(s)/Z0≥1, ||∇u||∞=G1≤C Q² (prior smoothing), ∫Z≤E0/ν. Zero datum trivial. The pressure kernel is K_{aij}=∂a∂i∂j G with G(z)=1/(4π|z|), full distribution. The actual pressure gradient g=K*(u_i u_j). The previous far-source closure 083e64... allocated K_far=(1−η(·/R_j^far))K, R_j^far=R_*(r_j/R0)^β, 0<β<1/5, η=1 near origin. The exact still-open near kernel is K_near=K−K_far. Multiplying K by a radial cutoff does not generally preserve the cross-term cancellation after replacing u(z) by u(z)−u(x): derivative-of-cutoff terms arise. Do not silently drop those terms.

## 2. NEW compact gradient-preserving source split
Let ψ be a nonnegative smooth radial mollifier of mass one, supported |z|≤1, ψ_l=l^−3 ψ(z/l), l>0. Define
G_l^μ=G−G*ψ_l,   K^μ_{aij}=∂a∂i∂j G_l^μ.
Newton's shell theorem gives G*ψ_l=G exactly for |z|>l. Indeed the full sphere average of G(x−sω) for |x|>s is G(x) by the mean value property; integrate the radial shells of ψ_l. Thus G_l^μ and all its distributional derivatives are supported in |z|≤l. The smooth remainder G*ψ_l has the usual scaling l^−1 (G*ψ)(z/l), so |K^μ(z)|≤C(|z|^−4+l^−4) at nonzero |z|≤l; its only singular distributional part is the original third derivative of G.

For any smooth solenoidal u, at each actual x,
(K^μ*(u_i u_j))_a(x) = ∫_{|z|≤l} K^μ_{aij}(z) [u_i(x−z)−u_i(x)][u_j(x−z)−u_j(x)] dz =:g_μ(x).
This is an exact *full-vector* anchored cancellation for the compact source split itself. In the distributional identity, the two cross terms vanish by ∂j u_j=∂i u_i=0, since K^μ retains the full ∂a∂i∂j factor, and the constant term vanishes by integral of a derivative of a compact distribution. The remaining test product vanishes to second order at z=0. When passing to the ordinary integral, all boundary contributions in integration by parts on |z|=ε are O(ε): the three combinations are ∂²G times product O(ε²), ∂G times first derivative O(ε), and G times bounded second derivative, multiplied by surface area O(ε²). Thus no contact term is discarded. Singular integrand with δ_z u² is absolutely integrable near zero at finite smooth times. No bounded uniform-in-time velocity or finite D3 used. This is the static Poisson counterpart of the exact moving-particle anchor in fe6068fc, not an assumption of axial reflection.

Take the new source radius l_j(t)=l_* (r_j/R0)^δ Q^−5/2, with δ≥β, δ>0, and fixed l_*>0 small enough that |z|≤l_j lies strictly inside the region η(z/R_j^far)=1 on every shell. Thus the original exact decomposition of the **remaining pressure source** becomes
K = K_far + K^μ + (K_near−K^μ).
K_far completely unchanged; K^μ has support where K_far vanishes, and K_near−K^μ is a smooth kernel near zero at each t (there equal ∂³(G*ψ_l)). This is a genuine replacement of just the concentrated near part, preserving the original pressure and no cancellation with an earlier allocated term. The remaining middle near kernel is not proved uniformly bounded: its lower cutoff can shrink rapidly. The time-dependent l_j is used only to split instantaneous pressure sources; no history weight or differentiated stock is introduced.

## 3. Uniform full micro-source force bound
Minkowski, ||δ_z u||∞≤|z|G1, ||δ_z u||₂≤|z|√Z imply
||g_μ||₂ ≤ C ∫_{|z|≤l} (|z|^−4+l^−4)|z|² G1√Z dz ≤ C l G1 √Z.
This retains every factor of the pressure gradient. Anchor is essential: a naive bound on raw z-independent stress with K^μ is not this estimate. Apply the actual existing high PRESSURE INPUT projection I_hi,j: g_{μ,j}=I_hi,j g_μ; contractivity on L² gives the same bound, and likewise any old receiving projection on g_μ. No L^p multiplier assumption (p≠2) is needed, and no truncation of the NS field is performed.

## 4. Insertion into ACTUAL earlier scalar/traceless receiving projections
More precisely, let ℛ_j^open denote the ORIGINAL surviving pressure functional at that time, incorporating the actual shell-only exterior selector ζ_j (or its existing complementary partition), the old I_hi,j, the scalar/tracefree decomposition and only the unallocated receiving pieces. It is linear in the actual force g. Keep all those masks identical. Earlier low-input pressure / low acceleration, microscopic pair-radius pressure and high traceless/high scalar cosine receiving pieces are NOT fed again into this operator. All estimates below are uniform for every such shell-only scalar weight bounded by one; in particular retaining the existing exterior selectors does not change the estimates. The old far-source allocation was the same linear functional on K_far*(u_i u_j). The still-open pressure was ℛ_j^open(K_near*(u_i u_j)); exact linear split produces the two new terms ℛ_j^open(K^μ*(u_i u_j)) and ℛ_j^open((K_near−K^μ)*(u_i u_j)), with no extra pressure term. This is the allocation meant here; not the sum over all pressure terms of every earlier equivalent ledger. The later relative-cap/joint radial/angular estimates modify actual geometry/mixed sectors and do not commute masks with pressure projections; any separate variable-center pressure weight or cap pressure exchange not represented by these original pressure functionals stays open and is not included in the claimed bound.

Original pressure residual pairings from FULL-ENERGY-CHAIN-CRITICAL-ANGULAR-BRIDGE and FAR-POISSON-CRITICAL-PRESSURE-SOURCE-CLOSURE have shell-only weights and receiving multipliers:
−(2c/3)Re(⟨Dh(u)g_j,M_j u⟩+⟨h,M_j g_j⟩).
Here h is the original |u|u or the already allocated complementary speed map, with ||Dh||≤C|u| and ||δDh||≤C|d| uniformly (prior estimates). Keep original scalar+traceless decomposition and the receiving projectors; we estimate only the K^μ contribution in the STILL OPEN pressure pairings. No new masks multiplying Fourier projectors.

For the bounded annular tensor multipliers (scalar including full mean+cosine on the retained low/intermediate receiving pieces, and corresponding traceless receiving pieces), commute the self-adjoint receiver projection through M_j and use the exact increment pairing. At fixed y, ρ~r_j, u_rec=P_rec u obeys
||δu_rec||₂≤ρ√Z, ||δu_rec||₆≤C√Z, ||δu_rec||₃≤Cρ^{1/2}√Z, ||δu_rec||₄≤Cρ^{1/4}√Z.
Same for actual u. Now
δ(Dh(u)g_{μ,j})=Dh(U)δg_{μ,j}+[Dh(U)−Dh(V)]g_{μ,j}(V),
and δh≤Cw|d|. Use Hölder only after these actual increments:
∫_X |δ(Dh g_{μ,j})| |δu_rec|
≤ C [||w||₆ ||δg_{μ,j}||₂ ||δu_rec||₃ + ||d||₄ ||g_{μ,j}||₂ ||δu_rec||₄]
≤ C ρ^{1/2} Z ||g_μ||₂.
The second pairing with δh and δg_rec has the same bound (||δg_μ||₂≤2||g_μ||₂). Bounded angular kernel and χ_jρ^−3 integration over r_j/4≤ρ≤r_j give only fixed annulus constants. Hence absolute micro-source contribution on each such receiving piece ≤C r_j^{1/2} l_j G1 Z^{3/2}.

For the actual retained high scalar CONSTANT piece (the previously closed high traceless and high scalar cosine pieces remain untouched), receiving threshold |k|≥1/r_j. The first direct mean pairing obeys
|⟨Dh(u)g_{μ,j}, P_hi u⟩|≤C||u||₆ ||g_μ||₂ ||P_hi u||₃≤C r_j^{1/2} Z||g_μ||₂
using ||P_hi u||₂≤r_j√Z and ||P_hi u||₆≤C√Z. The second direct mean pairing:
|⟨h,P_hi g_{μ,j}⟩|≤||h||₂||g_μ||₂≤C E^{1/4} Z^{3/4} l_j G1√Z.
No invented cancellation with the earlier high-output cosine allocation. This is a different upper bound for the actual remaining constant piece.

Since Z≤Z0 Q and Q≥1, G1≤C Q², l_j=l_*(r_j/R0)^δ Q^−5/2,
r_j^{1/2} l_j G1 Z^{3/2} ≤ C r_j^{1/2}(r_j/R0)^δ Z,
E^{1/4} l_j G1 Z^{5/4} ≤ C (r_j/R0)^δ Z Q^−1/4 ≤ C(r_j/R0)^δ Z.
Sum all dyadic shells (δ>0) and integrate time using ∫Z≤E0/ν. Consequently **the full actual compact micro-source part of every still-open critical pressure pairing has uniformly bounded absolute time action**, with finite constants independent of record count, number of reactivations, resolution, or hypothetical singular approach. This closes a genuine nonoverlapping pressure-source-distance sub-sector even when receiving pair radius is in the formerly open exterior. No restriction on instantaneous sign or velocity amplitude. No pair-action reuse and no D3 allocation.

## 5. Updated obligation and optional sharpenings
In the preferred master replace the existing open near pressure source R_p,near by R_p,μ+R_p,middle using the exact split above. Allocate only R_p,μ once to C_known; leave R_p,middle unchanged in sign. The master has a genuinely smaller pressure source band: ultramicroscopic pair sectors and fixed low pressure, high receiving angular/cosine, old far-source pressure AND this new compact micro-source component are controlled. Remaining middle source pressure is smooth at each finite time but source cutoff l_j can collapse; neither this fact nor the finite pair-exposure budget yields a uniform bound. Strong geometry, adverse mixed viscosity and unmatched boundaries unchanged. ¾D3 exactly preserved. No global proof.

If and only if a particular original pressure INPUT and receiving projector is already known uniformly bounded on L^{3/2}, another estimate is available on that exact subpiece: ||δ_z u||₃²≤||δ_z u||₂^{4/3}||δ_z u||∞^{2/3}≤r² Z^{2/3}G1^{2/3}; so ||g_μ||_{3/2}≤C l G1^{2/3} Z^{2/3}. Together with ||u||₆||δu_rec||₆≤CZ, and ||h||₃≤CZ for the constant scalar piece, it permits l_j∝r_j^δ Q^-2. This optional sharpening is NOT credited in the master because the existing sharp receiving projections may be only L² contractive. No new projection assumption needed by the proved Q^-5/2 result.

Exact rational regression companion checks the normalization/Newton identity for an explicit radial polynomial mass, the Fourier solenoidal annihilation, and exponent summability. Those tests support the algebra, not substitute for the continuum proof above.
