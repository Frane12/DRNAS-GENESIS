# CORE — common projected tensor, alpha and H⁻¹ commutator adverse witness on R³

27 Dec 2026. **DOKAZANO** exact centered cancellation of apparent K² and δ² scalar reserves, independent finite Fourier initial witness with adverse **joint** signs (not independent arbitrary tensors), and rigorous transfer to real compact smooth solenoidal R³ data and a nonempty true local NS interval. Fixed-energy concentration can evade both the stated sufficient high-K scalar sector and the actual joint scalar selector while retaining these adverse signs. No additional J_E/A or ¾D₃. **OTVORENO** actual infinite cumulative regeneration in one fixed physical fluid.

The standalone exact rational checker is core_p4_commutator_projected_exact.js, commit cd9b98f388ae68a3fa50a54e75dcf6314b8a21fb. All its assertions and exact outputs were replayed in the JS engine. It retains every finite generated Fourier mode and uses the actual pressure projection.

## 1. Centered H⁻¹ identity: negative reserves cannot be kept twice

Use P=∫ωᵀSω, q=Sω, p=P/Z, v=q−pω, L=−Δ, U=||u||²,Z=||ω||²,A=||Lu||², K=UA/Z², c=Z/U, χ=UY/(νZ²), π=p/(νc)=χ+K. Define G=∇L⁻¹ω, W_q=∇L⁻¹q; these are homogeneous L² tensors, well-defined via curl/div multipliers. Then

    C=⟨G,W_q⟩=⟨L⁻¹ω,q⟩, Ctilde=C/(νZ),
    δ=Ctilde−π=(C−pU)/(νZ),
    V_−1=||W_q||²−C²/U,
    V_v=||W_q−pG||²=V_−1+(C−pU)²/U,
    J_v=J_c+2pC,
    J_c=⟨u·∇L⁻¹ω,q⟩−⟨L⁻¹(u·∇ω),q⟩.

Let d0=U²/(2ν²Z³), s=log(U₀/U). In the previous exact scalar α identity, with ξ=(χ−b)_+/χ active,

    ξd0[−Q_*+c⟨G,F⟩−2νpA−νA′]
      = ξ(Ctilde−K)_s − ξ B_old − ξd0c(V_−1+J_c),
    B_old=(Ctilde−χ)²/2+χ(χ−1)+2χK+K²/2
          =δ²/2+δK+π²−χ.

Now d0c(V_v−V_−1)=δ²/2 and d0c·2pC=π Ctilde. Substituting these exactly, the apparent K² and δ² reserves and cross terms collapse:

    −B_old+δ²/2+πCtilde = χ(1+δ).

Hence the exact old scalar bracket is

    ξ(δ+χ)_s+ξχ(1+δ)−ξd0c(V_v+J_v)
      = I_{b,s}+ξ(δ_s+χδ)−ξd0c(V_v+J_v),

using I_{b,s}=ξ(χ_s+χ). The full α identity, with G1=∇ω−cG, ζ=d0||v||², F=∇p_NS⊗ω+2νΣ_j∂_ju⊗∂_jω and F_⊥ actual row-gradient projection minus G projection, therefore gives

    δ_s+χδ = d0c(V_v+J_v)−ζ−d0⟨G1,F_⊥−2ν∇v⟩.

This follows also without the mask by doing the same algebra on the unweighted full α identity on every nonzero smooth prefix. No fresh scalar K² or δ² credit remains after this normalization; keeping both forms as separate negative reaction is double accounting. The signed derivative/commutator/actual projected cross term is the same coupled physical identity, not an independent closure.

## 2. Original P4 exact calculation, independently reproduced

Use normalized periodic Fourier P4 initial coefficients from original_axial_highorder_h1_exact.py, denominator 16, 20 modes. The checker reproduces the full tensor audit 52104514501 (γ direction defined by H=W_q−⟨W_q,G⟩G/U and γ=⟨F_⊥,H⟩/||H||²). At ν=1/1000 exact:

    U=99/16, Z=137/16, A=219/16, P=1/2, p=8/137,
    χ=770319/18769, K=21681/18769,
    V=279761/70144, H²=431867/405504,
    γ=75345851/215933500>p,
    p−γ=−8594913587/29582889500,
    V′=25226378707/7207296000>0,
    T_α=9605800493/1315200000>0,
    C=1/4, Ctilde=4000/137, δ=−244000/18769,
    J_c=−33799/36864, J_v=−4483007/5050368,
    V_v=246089483/230633472,
    V_v+J_v=62048245/345950208>0,
    −J_v/V_v=614171959/738268449 <1,
    δ_s=−156459342461125/1409101444,
    δ_s+χδ=−157211173805125/1409101444,
    d0c(V_v+J_v)=10664542109375/1409101444,
    ζ=42842774390625/352275361,
    d0⟨G1,F_⊥−2ν∇v⟩=−873845412000/352275361.

These verify the centered cancellation exactly. This original seed has strong positive aligned forcing and positive α source, but V_v does **not** fully lose to the negative commutator, and the actual scalar joint selector is favorable at leading Euler concentration (ratio 145253291/169827570<1). Do not attribute the stronger counterexample below to the original P4 trajectory.

## 3. New stronger exact full Fourier witness

Multiply the original P4 conjugate mode pairs by the corresponding real factors

    representatives = [(0,1,0),(1,−1,0),(1,1,0),(0,0,1),(1,0,−1),
                       (1,0,1),(1,−1,−1),(1,−1,1),(1,1,−1),(1,1,1)],
    factors = [1,3,3,−2,−3,−4,−2,−2,−1,−1].

The real conjugate symmetry and k·û=0 remain exact. The finite rational checker computes the actual pressure −Δp_NS=tr(∇u²), q,J,F, G,W_q and full time moment derivatives; each tensor is from the same field. Exact:

    U=1023/32, Z=1741/32, A=3207/32, P=57/16, p=114/1741,
    Q=||q||²=196849/1024, V=342298237/1782784,
    C=57/32, J_c=−7604809/147456,
    J_v=−13180086901/256720896,
    V_v=6521578254449/148983693312,
    V_v+J_v=−1690898265647/223475539968<0,
    −J_v/V_v=22946531294641/19564734763347>1.

At ν=1/1000 the simultaneous adverse projected/alpha signs are

    Y=110793/32000>0, χ=113341239/3031081>1,
    γ=228397980849/366816894500>p,
    p−γ=−355823758685109/638628213324500,
    V′=94315323431051/387978368000>0,
    T_α=46876415019589/111424000000>0,
    ⟨F,G⟩=204666653/1536000>0,
    d0⟨G1,F_⊥−2ν∇v⟩=76901381510882500/9187452028561>0,
    δ=−17385000/3031081,
    δ_s=−145142046855366116875/220498848685464,
    δ_s+χδ=−145189337353926476875/220498848685464,
    d0c(V_v+J_v)=−9009317321650421875/220498848685464,
    ζ=5597266119833953125/9187452028561.

Thus the adverse transport commutator really dominates the centered homogeneous H⁻¹ variance on this same field, together with the adverse aligned and projected α terms. The δ derivative is retained, not assigned an artificially unfavorable sign. The result is initially a true periodic finite-Fourier field whose local full NS evolution has these strict signs for sufficiently small nonempty time by continuity, without spatial Galerkin truncation.

At ν=0 the same initial tangent (used only to establish strict limiting signs) gives

    γ=1629539284/2620120675>p, γ_uncentered=3274936/4146725>p,
    V′=7590627878509/31038269440>0,
    T_α=15000879813/35655680>0,
    ⟨F,G⟩=1637377/12288>0,
    ⟨G1,F_⊥⟩=C_p−c⟨F,G⟩=10371247/3928320>0,
    Z⟨F,G⟩/[U(Q+2P²/Z)]=709003187791/602481270204>1.

At the positive viscosity root ν_v=P/A=38/1069, Y=0, but Y′=T_α=9826309754753/23403745280>0; γ=12692556531272/19606363011025>p, γ_uncentered=46965021492/57627037325>p and V′=3669790378621/19057960960>0. All strict signs are useful for the amplitude tuning below. No α ratio is evaluated at Y=0.

## 4. Rigorous R³ localization, including actual low-frequency inverse terms

Let a be either periodic polynomial. Choose periodic vector potential A_p (all original modes nonzero), with curl A_p=a, and a real smooth compact envelope f with plateau and transition volume arbitrarily small relative to its core. Define a_L=curl(f(x/L) A_p(x)). This is real C_c∞ solenoidal, and in normalized Sobolev norms it is f(x/L)a(x)+O(1/L) including the exact curl correction. The envelope products of finite Fourier modes are wave packets f^d(x/L)e^(ik·x). For a bounded Fourier multiplier smooth at k≠0, each nonzero-center packet converges after normalization to multiplication by its value at k: Plancherel after frequency rescaling gives L^2/L^(3/2) error→0, and the same dominated convergence in Fourier L¹ gives uniform boundedness and small errors in L∞ where needed. Here normalized L² means division by L^(3/2), not an L^(3/2) Banach norm. Derivative symbols are polynomial and smooth envelope Fourier tails give the same with any fixed finite derivative. Product expansions then hold by the normalized L² estimate and uniformly bounded factors. Contractions of products converge after division by L³ to normalized torus averages times ∫ f^d; distinct nonzero centers are orthogonal in the limit. Taking envelope transition fraction small makes all finite ∫ f^d as close as desired to the common core volume.

The L⁻¹ operators in this problem require explicit attention to zero packets:

- G=∇L⁻¹ curl u is an order-zero multiplier of u. No zero packet in the initial polynomial, and ||G||²=U exactly under Plancherel, with no minimum valence frequency.
- W_q=∇L⁻¹ q=−Q_grad(u⊗ω). This uses the exact solenoidal identity q=div(u⊗ω). The mean of u⊗ω on the torus is **zero** for both seeds: every individual k mode has a single common complex phase times a real vector, while ωhat(k)=ik×û(k); conjugate pairs therefore cancel the mean uhat(k)⊗ωhat(−k). All nine coefficients are also checked in the exact script. Thus no leading zero-centered packet survives before the order-zero row projection. W_q and H pairings transfer without invoking a lattice gap.
- The second commutator term is ⟨∇L⁻¹(u·∇ω),W_q⟩ with ∇L⁻¹(u·∇ω)=−Q_grad(ω⊗u); this product's periodic mean is the transpose of the preceding zero mean. The first is ⟨u·G,q⟩. Thus Ctilde,J_c,V_v,J_v all transfer in normalized pairings by these order-zero multipliers, including the pressure-free but actual nonlinear transport commutator.
- Pressure gradient can be written −(I−P_Leray)(u·∇u), an order-zero multiplier on convection, whose mean itself vanishes in the periodic field and whose zero-centered correction in the localized field is small (use divergence form). Pressure Hessian uses polynomial derivative or the bounded Fourier Hessian projection of tr(∇u²); the zero mean of tr(∇u²) follows by integration by parts. All pressure contributions remain the full R³ ones.
- The mean of F need NOT vanish; for original P4 mean F_p has (2,3) entry +1/4, (3,2) entry −1/4, others zero, mixed F_J mean zero. We do NOT identify QF's zero-centered packet with zero. It can contribute to ||QF||² at leading order. However G,W_q,∇v,G1 have no leading zero-centered component, so all F pairings against these tensors converge by frequency separation and Q selfadjointness. In particular γ, FG, actual projected α cross and variance force converge to their periodic counterparts modulo envelope factors. The extra low-center component of QF is asymptotically orthogonal to these nonzero-center tensors and cannot reduce the leading norm. This is why the proof uses actual signed pairings and lower bound (not equality) for projected norm.

The U,Z,A,P, Q,V and Y' moments converge likewise. For Y' use Y'=Q+C_p+C_ν−νA' where A'=2(⟨N,L²u⟩−νB3), with N full projected convection; equivalently remove Leray only against the solenoidal tested L²u. All signs in section 3 are strict, and each required envelope factor approaches the common core volume. Choose a fixed suitable f and sufficiently large finite L. This proves an actual real compact solenoidal full R³ initial field having all strict adverse signs at sufficiently small positive effective viscosity. Its pressure source is nonzero on the plateau. It admits a true classical NS solution on a nonempty interval, and the signs persist for a possibly data-dependent short interval: the pressure, tensor pairings and commutator above are continuous in sufficiently smooth Sobolev topology, H² denominator is strictly nonzero, and all original masks are strictly active after choosing amplitude/viscosity. This is a true physical local result, not a transfer of an entire periodic trajectory or of a count of resolvable time intervals. It uses no L∞ Leray bound and no higher uniform norm as singular time approaches.

## 5. Both scalar selectors and common tensor absorption can be adverse at fixed U₀,ν

Choose the above fixed compact R³ adverse profile v, normalized to arbitrary prescribed energy U_*>0 by a constant amplitude. Euler initial tangent signs and ratios are invariant under amplitude changes in their proper dimensions. For each λ>0 use mass-preserving concentration u_λ=λ^(3/2)v(λx) as genuine *different* initial data, fixed target positive viscosity ν. This is not a family of fixed-ν scaled trajectories, but its instantaneous signs are those of v at effective viscosity ν_eff=νλ^(−1/2)→0. All strict Euler limiting signs persist for sufficiently large λ. With r=UZ/ν⁴, K=UA/Z²,

    U=U_*, Z∼λ², A∼λ⁴, P∼λ^(9/2), Y∼P,
    K fixed, r∼λ², χ∼λ^(1/2), V∼λ⁷, ζ∼λ,
    γ scales λ^(5/2), actual V′ scales λ^(19/2), T_α scales λ⁷,
    V_v,J_v,C-pU scale according to actual moments:
       V_v,J_v ∼ λ⁵, their negative ratio invariant.

Therefore the sufficient high-K scalar gate K≥max{const·r^(1/3), const·r^(1/5),1} fails for every fixed positive constants for sufficiently large λ. The proposed actual scalar criterion

    ξ d0 c⟨F,G⟩ ≤ ζ+ξ(3χ²/2+3K²/8)

also fails on this adverse family for each fixed bounded threshold b≥1: ξ→1, the ratio of left to right tends to Z⟨F,G⟩/[U(V+3P²/Z)]=Z⟨F,G⟩/[U(Q+2P²/Z)]>1, exactly the strict limit from section 3 preserved by localization. This does not invalidate either stated sufficient sector; it gives fields outside both. The projected cross, directional anti-damping, negative V_v+J_v, positive V′ and positive T_α occur simultaneously, not by combining different fields.

For the all-mask normalized variance storage X=r⁴ζ, h=(1+X)^(1/3)−1, d_X=U⁶Z/(2ν^18), pressure yields ||F_⊥||²∼λ^10 up to positive profile coefficient (nonzero ⟨F_⊥,H⟩ from the Euler limit). Hence X∼λ⁹, h′∼λ^−6 and transformed norm cost h′d_X||F_⊥||²/(2ν²c)∼λ⁴. By contrast transformed linear drift and actual diagnostic gradient damping scale λ³ (∇v²∼λ⁹), as does the quadratic lower damping based on X²/(sqrt K r^(9/2)). Thus the positive projected norm cost cannot be bounded pointwise by a uniform fixed multiple of those reactions from energy/viscosity alone. The shared square and actual signed tensor contraction are still essential: the norm source is not the true net variance production, and no separate estimate of its norm is asserted to be necessary for all possible proofs.

Alternatively, at fixed U_* choose exact fixed-ν concentration λa_*v(λx) with an added disjoint low reservoir and tune amplitude around Y=0 (ν_v=P/A for the fixed compact base). This realizes arbitrarily large K∼λ with fixed χ>b and ζ∼λ² as in CORE_COUPLED_ALPHA_SMOOTH_THRESHOLD_RETURN_AND_VARIANCE_OBSTRUCTIONS.md. The positive-viscosity-root signs in section 3 persist in localization because moments and root ν_v vary continuously; the uncentered γ>p needed for this reservoir construction was explicitly checked. For each λ choose reservoir separation sufficiently large: Q and homogeneous inverse gradient are translation-invariant L² multipliers, pressure gradient is additive before multiplication because the convective supports disjoint, and the mixed pressure-times-ω terms tend to zero in L² as separation grows. All cross pairings vanish by translation/compact approximation; for fixed λ choose errors as small as needed. Projection off G is now against the total U_*, so large-packet H² leading λ³ and F_W leading λ⁵ use the **uncentered** γ ratio, not the original centered one. This construction may enter the high-K sufficient scalar sector and is not claimed to evade it. It still demonstrates large actual variance and projected anti-damping at bounded χ on the same initial fields. Neither concentration identifies different initial fields as one evolution.

**Remaining barrier:** the actual full nonlinear time-compatible cumulative bound, possibly exploiting the true δ derivative and signed projected square beyond every pointwise sufficient sector. The present strong joint instantaneous obstruction is not an infinitely regenerating fixed datum, an extinction path or a singularity theorem. **GLOBAL REGULARITY — OPEN.**