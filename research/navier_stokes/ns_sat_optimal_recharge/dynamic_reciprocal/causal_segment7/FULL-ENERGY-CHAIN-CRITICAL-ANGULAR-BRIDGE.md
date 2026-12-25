# Full energy chain: radial compression, modal phase and a closed critical angular pressure sector

25 December 2026. **Exact orientation-averaged longitudinal/transverse pressure exchange; uniform actual compression/expansion/transverse kinetic production and transfer action on adaptive fine pair scales; closed high receiving-frequency traceless angular part of the remaining critical pressure force.** Preserve FULL-MODAL-CAUSAL-GRADIENT-RESPONSE.md and previous net-stock ledger. The full prefix R_new remains open; no global regularity proclamation and no new assumption.

## 1. Radial material geometry from the same mode history

Use one smooth unforced solenoidal R³ NS trajectory. E=||u||₂²/2, Z=||ω||₂², A2=||Δu||₂², M=running max Z, Q=M/Z0, L=log Q (Z0>0, zero initial datum trivial). Prior bounds G0=||u||∞≤C Q, G1=||∇u||∞≤C Q², ∫Z≤E0/ν, P*=∫A2/M²<∞ uniformly on existing smooth prefixes. Retain the exact previous modal source and K+V+B=1 (V physical weighted viscosity, B record normalization, not physical dissipation).

At actual endpoints X±y/2 let ρ=|y|, n=y/ρ, d=δu, q=n·d, d⊥=d−qn, F=δ(−∇p+νΔu), D=D₂. For the full phase-coherent velocity field,
q/ρ=∫₀¹ nᵀ S(X−y/2+sy)n ds,
where the antisymmetric endpoint velocity gradient does not enter the longitudinal contraction. The phase dependence is essential: d̂ in the common X coordinate is 2i sin(k·y/2) û, while q_± is a nonlinear active-set function of the actual inverse Fourier sum, not a sum of independent modal negative parts.

Define physical relative kinetic stocks W_−=q_-²/2, W_+=q_+²/2, W_⊥=|d⊥|²/2. Their sum is |d|²/2 without weighting by the speed J. Exact equations, including all signs:
(D−νΔ_X)W_−=−1_{q<0} q n·δ∇p + 1_{q<0}(q/ρ)|d⊥|² −ν 1_{q<0}|∇_Xq|²;
(D−νΔ_X)W_+=−1_{q>0} q n·δ∇p + 1_{q>0}(q/ρ)|d⊥|² −ν 1_{q>0}|∇_Xq|²;
(D−νΔ_X)W_⊥=−d⊥·δ∇p −(q/ρ)|d⊥|² −ν|∇_Xd⊥|².
These use Dρ=q, Dn=d⊥/ρ, Dq=|d⊥|²/ρ+n·F, the exact q±² weak chain rule; on q=0 gradients vanish almost everywhere on the level set. Angular exchanges sum to zero before any inequalities. The three nonnegative viscous terms sum to ν|∇_Xd|² once; angular transfer is not viscosity.

**Stronger pressure exchange cancellation at each full radial shell:** for fixed ρ, after averaging all directions and integrating X,
∫_{S²,X} q(n·δ∇p)=0.
Indeed Fourier in X gives the tensor ∫_{S²} n⊗n · 4 sin²(k·ρn/2)dΩ. It is axially invariant about k, hence maps k to a multiple of k; pairing with û⊥k vanishes. The full relative pressure ∫_X d·δ∇p=0 at each y by solenoidality. Therefore BOTH the full longitudinal pressure (compression+expansion) and the transverse pressure have zero signed radial-shell integral. Pressure still exchanges arbitrarily signed energy between compression and expansion, and redistributes within directions/space. No claim that each active sector has zero pressure or that the original J-weighted stocks enjoy this identity. The cancellation applies also to any radial shell weighting independent of X.

## 2. New uniform actual local pair production action (kinetic sector, not critical J sector)

Let R_j=2^-j R0/Q, j≥0, and G_j(y)=exp(−ρ/R_j)/(4π R_j²ρ) be the same normalized Helmholtz resolvent kernel as the preceding energy partition. Set S_{j,a}=1/2∫∫G_j W_a, a=−,+,⊥. Their sum is the exact nested kinetic stock K_j=1/2∫w_j|û|²; its relation to the modal history and adaptation is already proved. Thus a real spatial compression decomposition of the same modal energy, with no reset. Sum the three equations above against G_j/2:
S_{j,a}'=D_{j,a}+P_{j,a}+A_{j,a}−V_{j,a}+B_{j,a}.
D=1/2∫G'_j qW_a is signed radial transport, P and A are the pressure and angular terms above integrated with G_j/2, V is the indicated nonnegative common-translation viscosity, B=1/2∫∂_tG_j W_a includes the entire moving-radius correction. The sums of P,A vanish; the sum of V equals ν Z_j^tail from the actual Fourier kinetic ledger. Sum D is the full signed nonlinear energy flux Π_j, sum B is the actual Fourier moving-filter term. No angular exchange or pressure work can be counted as physical loss.

In this kinetic diagnostic the entire production/transfer action is uniformly finite across all selected fine scales, including after arbitrary repeated local reactivation. To prove this after the exact exchange identities, use
||d||₂≤ρ sqrt Z, ||d||∞≤2G0, ||δ∇p||₂≤2G0 sqrt Z,
||∇_X d||₂≤ρ sqrt A2 (actual common translation);
∫G_j ρ=2R_j, ∫G_j ρ²=6R_j², ∫|G'_j|ρ²=8R_j, ∫|∂_tG_j|ρ²≤36 L'R_j².
Last follows from ∂_tG_j=(2−ρ/R_j)L'G_j, with moments ∫ρ³ G_j=24R_j³. These are exact full-space shift identities, using the full pressure Poisson equation for ||∇p||₂≤G0 sqrt Z.

Even the more informative spatial absolute production integrals (within one local component, then sum a) are bounded:
∑_a ∫|G'_j q W_a|/2 ≤ C R_j G0 Z,
∑_a ∫G_j |pressure density_a|/2 ≤ C R_j G0 Z,
∑_a ∫G_j |angular density_a|/2 ≤ C R_j G0 Z,
∑_a V_{j,a}≤Cν R_j² A2,
∑_a∫|∂_tG_j|W_a/2≤C L' R_j² Z.
For pressure use Cauchy in X on |d||δ∇p|; for angular and transport use ∫|d|³≤2G0 ρ²Z, with ρ^-1 in angular exchange. This is not an absolute sum over individual Fourier triads. It is the action of actual material pressure and compression sectors with all signed transfers first identified.

Summing scales (∑R_j=2R0/Q, ∑R_j²=(4/3)R0²/Q²) and time:
**∑_{j,a}∫₀ᵀ (|S_{j,a}'|+|D_{j,a}|+|P_{j,a}|+|A_{j,a}|+V_{j,a}+|B_{j,a}|) dt≤C(E0/ν+ν Z0² P*+Z0)**,
where constants depend on u0,ν,R0 and harmless geometry, not record count, scale count, or T prior to any candidate finite singular time. For the moving part use ∫L' e^-L≤1. This also follows for local signed densities as above. Thus actual unweighted physical compressive speed, expansion and turning energy have a truly finite total variation/action in these adaptive fine pair probes, not just finite exposure. Unlike a normalization-only decline of stock, the pressure and angular exchange and actual viscous rates have now been bounded separately only after their exact reassembly. As before the nested probes overlap in physical energy; their finite total is a bounded diagnostic multiplicity, not a second store of joules. The disjoint spectral b_j partition is the physical energy account. None of these terms is charged to the 3/4 D3 master reserve. This does not control the critical extra speed factor J or the unweighted b=q/ρ compression rate on all distances.

## 3. New closed extreme receiving-frequency angular part of the actual critical pressure source

Now return to the exact net critical ledger from PRESSURE-VISCOSITY-COMPRESSION-RADIAL-LEDGER.md, not the diagnostic kinetic account above. On the outside of its current microscopic cutoff there is no memory weight in the pressure force: current kernel K0=ρ^-3(κI+3nnᵀ), κ=1/4. The annular shell-only weights (χ_j times exterior selector) are independent of X. Let r_j=2^-j r0 denote these *physical annular radii*, distinct from the shrinking Helmholtz probe radii above. Choose the smooth dyadic radial partition already permitted there (uniformly scaled compact annulus profiles). Keep the existing high PRESSURE cutoff k_j=k0 (r0/r_j)^{1/6}, with p_hi,j its scalar high projection. Let H_pair=δh, h(u)=|u|u, f_j=Dh(u)∇p_hi,j, g_j=∇p_hi,j; all from the actual same u. The pressure part of the uncovered current force is
−(c/3)∫∫ χ_j [δf_jᵀ K0 d+δhᵀ K0 δg_j]
times shell-only selector. No viscosity is split or duplicated here.

Decompose κI+3nnᵀ=(κ+1)I+(3nnᵀ−I). For the second, traceless angular kernel, define
`M_j(k)=∫χ_j(y) ρ^-3 (3nnᵀ−I)(1−cos(k·y))dy.`
This is the actual increment Fourier multiplier up to a factor 2; retain the factor:
P_j^tf=−(2c/3) Re[⟨f_j,M_j u⟩+⟨h,M_j g_j⟩].
The displayed pairings include all phase-coherent products at their receiving frequencies. **Exact angular zero mean** ∫χ_j ρ^-3(3nnᵀ−I)=0 removes the constant term of the multiplier, so M_j is *only* the negative cosine transform of a compact, smooth, mean-zero scaled annular kernel. Repeated integration by parts proves
||M_j(k)||≤C_N (r_j |k|)^−N for r_j|k|≥1,
for each fixed integer N, uniformly in j. At small frequencies the same zero-mean kernel with 1−cos gives O((r_j|k|)²). This cancellation applies to the actual paired nonlinear force, before taking absolute values. It cannot be inferred merely from sign of an individual radial pressure tensor.

Fix any α>0. Split the exact pairing by the sharp or smooth scalar **receiving-mode** cutoff r_j|k|≥Q^α (for smooth cutoff take support on that set), distinct from the already allocated original pressure input cutoff k_j; no changing the trajectory. Projection commutes with the multiplier. Because all exterior current shells obey r_j≥C r0 Q^-2 and r_j≤r0, their count is O(1+L). The following estimate also covers the necessary finite fixed outer layer. The full projected force satisfies ||f_j||₂≤C G0² sqrt Z, ||g_j||₂≤G0 sqrt Z, ||h||₂≤G0 sqrt(2E0), ||u||₂≤sqrt(2E0). This uses Dh operator bound, Poisson pressure and contractivity of the specified pressure projector, with no regularity assumption beyond the prior local smoothing. Consequently
∑_j |P_j^tf,extreme output| ≤ C_N(1+L) Q^-αN G0² sqrt(E0 Z).
Choose N with αN≥3; (1+L)Q^-1 is bounded. It follows that
**∫₀ᵀ ∑_j |P_j^tf,extreme output| dt ≤ C_{α,T,u0,ν} E0 / sqrt(ν)**,
by ∫ sqrt Z≤sqrt(T E0/ν). Constants independent of record count and spatial cutoff. This is a genuine additional closed signed *critical-source pressure sector*, not merely the kinetic approximation. On previously uncovered exterior pressure pairings only, assign this portion to C_closed. No D3 debit, no assumption of finiteness of D3, no reopening of the memory and no use of other closed pressure pieces a second time. This estimate does NOT cover high PRESSURE input interacting into intermediate receiving frequencies (the two cutoffs are different). It only covers the extreme-output traceless angular portion where the physical annulus is wide compared with the receiving wavelength.

For the isotropic part, the analogous multiplier is a fixed annular mean m_j=∫χ_jρ^-3 times I minus its rapidly decaying cosine transform. The same extreme-output estimate handles the oscillatory piece. For the **constant** part in the fully unfiltered paired force,
⟨f_j,u⟩=2⟨h,g_j⟩, since Dh(u)u=2h.
Thus it is proportional to the true local signed pressure production in Y' +D3=−⟨h,∇p⟩. But with a receiving-mode cutoff and the j-dependent pressure input this is not the whole Y derivative: the two correlations and the complementary modes must be retained. In particular summing that local identity over j and also spending its D3 would double count. We have not made that substitution. This is precisely where the remaining isotropic/phase-coherent pressure transfer differs from a zero-mean angular exchange. One cannot infer its sign or peak cost from the modal kinetic action alone.

## 4. Status of the full balance

The master S_net'+3/4 D3+Q_retained+I_transfer ≤ C0 S_net+C_closed+R_new is retained, with the established pressure portion in Section 3 now allocated once to C_closed. The actual residual after this refinement still contains the scalar-mean/phase-coherent pressure output, remaining intermediate-output angular pressure, mixed viscosity and strong current compression coupling. Section 2 gives the complete actual kinetic exchange action in adaptive fine probes; Section 3 closes an actual high angular critical pressure sector. The finite source g of the weighted modal causal ledger does not yet rule out concentration of the **remaining** critically weighted production on arbitrarily short intervals, and none of these bounds is inflated into a uniform prefix upper bound on the whole R_new. The existing conditional R³ continuation criterion is unchanged. No global proof.

Companion JS validates 512 rational radial/angular/pressure kernel identities; analytic continuum estimates are detailed above. No discretization is used as proof of the open inequality.
