# Traceless angular shells: exact uniform dyadic receiver symbol and finite coherent sign

Actual receiving multiplier from FULL-ENERGY-CHAIN-CRITICAL-ANGULAR-BRIDGE:
M_j(k)=∫χ_j(y)|y|⁻³(3nnᵀ−I)(1−cos(k·y))dy, χ_j nonnegative radial scaled shell profile. The actual pressure pairing is −(2c/3)[<Dh(u)g_j,T_j u>+<h(u),T_j g_j>], with the original high-input and low/intermediate receiving projections, shell-only selector and masked compact source. This note does not commute the x,z-dependent strong source mask with any Fourier multiplier. No extra physical budget.

## 1. Exact radial symbol and true uniform receiver sum

For k≠0, angular symmetry gives a scalar traceless symbol, and the spherical Bessel identity yields
M_j(k)=m_j(|k|)(k̂k̂ᵀ−I/3),
m_j=12π∫χ_j(ρ) j₂(|k|ρ)dρ/ρ.
Derivation: angular constant part zero; longitudinal contraction 3μ²−1=2P₂(μ), and ∫_S² P₂(μ)cos(s μ)dΩ=−4π j₂(s). Thus minus the cosine longitudinal part is +8π j₂(s), and the scalar coefficient is 3/2 times that. No missing tensor constant. For low receiving s≤1, j₂(s)=s²/15−s⁴/210+…>0 (alternating series with decreasing terms); equivalently leading m_j=(4π/5)|k|²∫χ_j ρ dρ plus higher powers. For large s the explicit expression j₂(s)=(3/s³−1/s)sin s−3cos s/s² gives |j₂(s)|≤7/s; smooth profile cancellation yields stronger bounds if needed. Therefore for scaled annuli ρ~r_j=2^-j r₀, |m_j(k)|≤C min((r_j|k|)²,(r_j|k|)^−1) and
**sup_k Σ_j ||M_j(k)|| <∞**
by geometric summation on either side of r_j|k|=1. The bound also holds after the original shell-only scalar selector ≤1 and scalar receiving multiplier ≤1. This is a genuine uniform linear receiver-sum bound, no dependence on number of admitted fine shells.

However the actual source is different for each j (both compact split/mask and high pressure projection), and f_j=Dh(u)g_j is likewise different. One cannot factor it out of the dyadic sum. A useful exact square-function organization is
|Σ_j <f_j,T_j u>|≤(Σ_j |||T_j|^{1/2} f_j||₂²)^{1/2}(Σ_j |||T_j|^{1/2}u||₂²)^{1/2},
where sign(T_j) has operator norm≤1 and the second factor ≤C||u||₂ by the uniform sum. A corresponding pairing uses h and g_j. This removes a receiver-only mode count, not the source square-function cost. The unresolved actual source-side factor is Σ_j∫ ||T_j(k)|^{1/2} f̂_j(k)||² dk. No independent proof of a uniform bound for that factor is supplied here; this is a precise organization of the remaining obligation, not a renaming as a closed lemma. The strong source mask is not a Fourier projection and its masked kernel force need not itself be longitudinal.

## 2. Concrete coherent leading sign with actual solenoidal Fourier data

On periodic cube, take mean-normalized real velocity u=A(e₁+εv), with small ε>0 and A>0, where finite Fourier positive representatives are
p=(1,0,1), v̂(p)=e₂;
q=(0,1,0), v̂(q)=e₁;
k=p+q=(1,1,1), v̂(k)=i(e₁−e₂);
l=(0,0,1), v̂(l)=e₁,
plus conjugates. All k·v̂(k)=0 exactly, and support spans three spatial dimensions (the additional l prevents relying on a planar invariant axis). This is an actual full 3D periodic NS initial configuration, not independently assigned pressure signs or a prescribed matrix. Its mean is nonzero, so do not equate it with a compact finite-energy datum on ℝ³. Frequency dilation by integer K preserves solenoidality.

Full exact rational pressure convolution yields 12 nonzero pressure modes, p̂_v(k)=−2/3 and p̂_v(−k)=−2/3, and only these two modes contribute to ∫v₁∂₁p_v=−4/3; for ±p, v̂₁=0, for ±q and ±l, k₁=0. All products retained. For the unmasked full Poisson gradient g_v this identity is independent of viscosity. Under integer frequency dilation K, the corresponding value is −4K/3, with the same p̂ coefficient at ±Kk. The exact JS regression independently computes every pressure coefficient, not just triad formulas.

For the compact unmasked difference K^μ_Rc−K^μ_L, its Fourier pressure force is the actual full gradient multiplied by λ_j(k)=ψ̂(L |k|)−ψ̂(R_c |k|). At the resonant wavevector, λ_j>0 if e.g. 0<L<R_c and |k|R_c≤π: ψ̂ is the radial average of sinc over the nonnegative unit-mass radial mollifier, sinc strictly decreasing on (0,π]. Also λ_j>0 if |k|L small enough for ψ̂(Lk)>3/4 and |k|R_c large enough for |ψ̂(R_ck)|<1/4 (continuity and decay), with actual cutoffs fixed. These are checkable conditions; for arbitrary intermediate radii the scalar difference's sign is not assumed.

Fix any finite set of shell indices that are actually admitted by their shell-only selectors, with the resonant wavevector in both actual high-input pressure mask and the retained low/intermediate receiving projection (and multiplier nonzero), λ_j>0, and |Kk|r_j≤1 so m_j>0. If other pressure wavevectors are masked, they contribute zero to the leading signed pressure pairing because of their exact v₁/g₁ zero above. If receiving mask annihilates resonant k, this witness does not apply; no moving the mask to make it work.

At small ε, h(u)=|u|u near positive mean expands
h(A(e₁+εv))=A²[e₁+ε H₀v+O(ε²)], Dh(u)=A[H₀+O(ε)], H₀=I+e₁e₁ᵀ.
The full pressure gradient of constant+εv is A²ε² g_v (constant cross terms vanish by incompressibility), and with the chosen unmasked compact multiplier and high input use its projected g_v,j. For each k≠0, M_j u=−m_j u/3 on transverse velocity and M_j g=2m_j g/3 on longitudinal unmasked pressure. The mean is killed by M_j(0)=0. Thus the cubic coefficient in the paired force is
A⁴ ε³ (m_j(K|k|)/3) λ_j(Kk) × (−4K/3) = −(4K/9) A⁴ ε³ m_j λ_j.
Indeed the transverse isotropic pieces vanish by solenoidality, and symmetry of H₀ leaves only v₁g₁. So the physical signed pressure contribution −(2c/3) times this pairing is strictly positive in every such shell for sufficiently small ε. The O(ε⁴) remainder follows from actual smooth h near positive mean, with uniform Dh,D²h bounds on the ball |εv|≤1/2, L²-bounded projections and finite Fourier v,g. For any finite admitted hierarchy one may choose common sufficiently small ε; no sign is asserted for all ε or all profiles. This exhibits a genuine coherent sign mechanism, not independent triad absolute values.

To restore actual strong source mask within each such FIXED shell parameter set, choose A→∞ keeping small ε>0 fixed. For almost every pair with nonzero δ_z v, |δ_z u|=A ε |δ_z v| exceeds the finite prescribed A_j(|z|), while for δ_z v=0 the stress itself is zero. By dominated convergence for the smooth compact difference kernel (L>0), the actual masked force divided by A² tends to the corresponding unmasked force, in L² of the periodic cell; apply the actual pressure input projection contractively after this limit. h/A² and Dh/A fixed on the scaled field. Thus for any finite admitted hierarchy with these shell/cutoff inequalities and constants held fixed, the strictly positive leading sign persists for sufficiently large A even using the genuine strong mask. This is conditional on the actual frozen source parameters and shell cap; if they change with initial data, recheck the conditions. It is not a sign assignment to the masked source, nor a uniform estimate of its magnitude.

## 3. Essential scope limit

At an actual initial field Q=1; the original exterior selector r_j≳r₀ Q⁻² admits only O(1) shells, **not an arbitrarily fine hierarchy**. A fixed finite Fourier field also eventually loses all high input at sufficiently fine r_j since k_j=k₀(r₀/r_j)^1/6 grows. Thus one cannot impose a fictitious large Q or call this periodic finite-shell construction a full actual same-trajectory many-fine-shell counterexample. An arbitrarily long formal hierarchy of receiving and high-input scales can occur only in families with appropriate frequency and record evolution; the actual adaptive source radii and exterior masks must then be verified from that same trajectory. This note establishes an exact uniform receiver symbol sum and a conditional finite coherent positive pressure sign mechanism on actual solenoidal data. It does not show simultaneous many active exterior shells in the user's full R³ trajectory, does not invalidate any earlier closed source portion, and does not close or refute the actual unmatched cumulative R_rem. No dissipation spent.
