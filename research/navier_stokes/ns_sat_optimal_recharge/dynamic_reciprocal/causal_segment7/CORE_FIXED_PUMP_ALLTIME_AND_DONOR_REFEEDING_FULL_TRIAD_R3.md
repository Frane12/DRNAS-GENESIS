# CORE: fixed-datum all-time pump limitation versus genuine donor reverse flux and refeeding

**DOKAZANO, scoped.** In the explicit slow-pump shear history, one fixed initial field has finite total signed/absolute weighted receiver feeding, although infinitely many arbitrarily small sign crossings are not ruled out. Separately, actual full nonlinear NS triad dynamics can reverse a low donor from feeding higher modes to receiving energy back from them, even during strictly positive total enstrophy growth and χ>1. A fixed pump monotonicity assumption is therefore not legitimate in general. Both results concern real compatible histories, not singular counterexamples. A finite repeated-regeneration construction varying initial A and N does not answer the fixed-datum infinite question.

## 1. One fixed explicit pump: all-time receiver feeding finite

For the true periodic 2D3C shear of CORE_SLOW_PUMP_ACTUAL_REPEATED_HIGH_RECEIVER_R3.md, fix physical positive ν and one amplitude M_amp>0, hence ε=ν/M_amp>0 fixed. In fast time σ=M_amp t, parameter a∈[0,1] fixed, U=a e^(-εσ) sin y, and complex W component b solves
`b_σ+iU b=ε(b_yy−b),quad b(0)=a.`
The coefficient of each receiver mode is governed by exact neighbor Duhamel; forcing F=−iUb. Energy gives ||b||₂≤a e^-εσ (mean normalization). Therefore ||F||₂≤a²e^-2εσ. In particular
`∫_0^∞ Σ_n |Re( b̄_n F_n)| dσ ≤∫||b||₂||F||₂ dσ ≤a³/(3ε)<∞.`
The unsigned and positive cumulative energy injection of all receivers is bounded, irrespective of how many windows overlap. Exact receiver damping also sum finite by energy. The weighted receiver analogue follows from finite derivative estimates: B_m=||∂y^m b||₂ obeys
`dB_m/dσ≤−ε B_m+a e^-εσ Σ_{j=1}^m binom(m,j) B_{m−j}`
(using a regularized norm at zeros; skew imaginary multiplication cancels). Induction via variation of constants yields B_m≤C_m(a,ε)e^-εσ for each finite m, explicitly for m=1, B_1≤(a²/ε)e^-εσ(1−e^-εσ). Thus ||F||_{H^m}≤C e^-2εσ, and
`∫Σ_n (1+n²)^m |Re( b̄_n F_n)| dσ ≤∫||b||_{H^m}||F||_{H^m} dσ <∞.`
Each actual complex receiver coefficient has finite variation by Duhamel, with envelope
`∫|b_n′|≤|b_n(0)|+2∫|F_n|;`
weighted ℓ² norm of this envelope finite for all fixed m by the preceding estimates. Infinite very small phase/sign switches are not excluded by finite variation, but divergent cumulative amplitude/energy injection is excluded in this explicit fixed datum. The total slow pump action is ∫_0^∞U_amp(t)dt=a M_amp/ν, finite. Previous arbitrary finite number of lobes takes larger M_amp/ν (different data), never a fixed datum limit. This all-time calculation uses no global theorem for general NS and does not apply to a dynamically replenished donor.

## 2. Full Fourier triad with genuine donor outflow and reverse inflow

On (2π)^3 use mean integrals, viscosity ε≥0 in fast time σ, choose integer N≥2. Low donor d=(0,1,0); high vectors p=(N,0,1), q=(-N,1,-1), with p+q=d and difference h=p−q=(2N,−1,2). For real odd sine convention û(k)=i a_k, û(−k)=−i a_k, take a_p=(0,1,0), a_q=(1,N,0), a_d=−δ e_x where δ>0 small. All perpendicular to own k. To remove the exact two-direction spatial symmetry add one independent vector ℓ=(0,0,1) with a_ℓ=δ² e_x; this is outside span{p,q} for N≥2, preserves divergence-free and odd parity. It makes the initial spectrum genuinely three-dimensional. This tiny independent vector does not create an extra source at d initially; any other jet effect is O(δ²).

The full nonlinear Fourier law is `Nhat(k)=−iΠ_k Σ_{j+l=k}(û(j)·l)û(l)`. For initial high pair only, and also with the low donor present, the two ordered high pairs give exactly
`Nhat(d)=i e_x.`
Indeed a_p·q=1, a_q·p=N; their projected sum a_q+N a_p has projection e_x at d. The full pressure at d is nontrivial: tr(A_mat²) hat(d)=2N, p̂(d)=2N since |d|=1; thus this is not a pressure-free triad model. The real donor nonlinear power Re[û(d)^* Nhat(d)] is initially −δ (conjugate partner same); viscosity initially gives another negative energy contribution of order εδ².

At δ=0, ε=0, only p,q high modes are initially nonzero, but full nonlinear evolution generates modes d and h (and their conjugates). There is no Galerkin restriction: all terms of the exact first and second time jets are included. For clarity write H=|h|²=4N²+5; actual generated amplitudes Nhat(d)=i e_x, Nhat(h)=i g_h, g_h=Π_h e_x, ||g_h||²=5/H. At high p and q, derivative of the full nonlinear source at initial δ=0 gives pairwise contractions
`Re[û(p)^* ∂σ Nhat(p)]=−N²+3N²/H,`
`Re[û(q)^* ∂σ Nhat(q)]=N²−2+N²/H.`
These follow from both generated d,h paths. For example d+(−q)=p gives −N²; h+q=p gives 3N²/H, since g_h·q=N/H and a_p·g_h=2N/H. For q, d+(−p)=q gives N²−1; p+(−h)=q gives −1+N²/H. Their unweighted sum plus new generated squares 1+5/H is zero, checking energy conservation exactly.

With Z=||ω||², P=<ω,Sω>=Re <Lu,N> in Euler instant (same nonlinear term for NS), these yield P(0)=0 and
`P′(0)/2=1+5+(N²+1)(−N²+3N²/H)+(N²+2)(N²−2+N²/H)=2.`
Thus P′(0)=4 exactly for every N≥2, including ALL initially generated modes. If one falsely froze the low donor or dropped h, this positive jet would be wrong.

For δ>0 (without tiny independent vector), the initial nonlinear power in p,q is δN² and δ(1−N²), respectively, while donor −δ; weighted by |k|² and conjugates this gives P(0)=2δ exactly. Adding ℓ amplitude δ² perturbs by O(δ²) at fixed N. Let δ small and effective ε=δ² or smaller. Uniform short-time smooth existence and parameter-continuity including ε=0 for these fixed finite smooth data follow from usual local H^m energy estimates, m high; no arbitrary global existence assumption. P′ remains near 4 uniformly for σ∈[0,2δ] as δ→0. Therefore on that whole interval
`P(σ)=2δ+4σ+o(δ)>0,quad Y=P−ε A>0,quad χ=UY/(ε Z²)>1`
for small δ, since A,U,Z bounded finite, U,Z have nonzero limits, ε≪δ. Physical viscosity ν>0 fixed by u_phys=(ν/ε)u(x,(ν/ε)t), so positive growth and χ invariant as appropriate under this amplitude/time mapping.

The actual low receiver amplitude and power evolve, by full smooth Taylor expansion on the same history:
`û(d,σ)= i(σ−δ)e_x+O(δσ+σ²+δ²σ),quad Nhat(d,σ)=i e_x+O(δ+σ).`
Viscosity correction is subleading with chosen ε. Hence donor nonlinear power is negative near σ=0 (or σ=δ/4), and positive near σ=2δ (or 7δ/4); its actual total band-energy derivative has same signs because viscous term O(εδ²). Contribution from the two original high modes is i e_x+O(δ) there by continuity, while other newly available pairs contribute only O(δ) in low source. This is a genuine low-mode **outflow→inflow** reversal driven by the high pair, with all generated modes retained, not an imposed return. Pressure participates through projection. Positive whole-field enstrophy growth throughout the reversal makes it distinct from merely a decaying passive pump. The claim is one strict donor regeneration event, NOT infinitely many, and not a universal direction/order of reversals.

## 3. Rigorous conversion to finite-energy R³ with full pressure

For these fixed finite δ,ε,N, let V^a(x,σ), p^a(x,σ) be periodic true solutions initialized by a times each full triad-plus-ℓ datum, a∈[0,1]. Uniform local high Sobolev bounds and smooth parameter dependence hold on the short horizon [0,2δ] (choose δ sufficiently small); mean velocity remains zero, pressure choose zero mean. Let A_per^a be periodic zero-mean curl potential, A_per^0=0. As in previous full localization proof, choose compact slow envelope a(X)=1 on a plateau, with sufficiently small transition volume to preserve strict signs. Set
`W_R=curl A_per^{a(x/R)}(x,σ),quad p_R=p^{a(x/R)}(x,σ).`
Exactly compact solenoidal velocity; its full approximate unprojected residual `∂σW_R+(W_R·∇)W_R+∇p_R−εΔW_R` is O(R^-1) in each fixed derivative sup norm because each periodic member solves the local fast-variable equation. Thus residual L^p derivative norms O(R^{3/p−1})→0 for p>3, H^m norm O(R^1/2). The pressure ansatz is used only to estimate residual: actual true solution from W_R(0) is unforced, pressure determined by its own Poisson equation, and projection kills the approximate pressure gradient in the error equation. The full finite-horizon stability proof (heat P div L∞ bound t^-1/2, Lp→L∞ on residual, iterative W^{m,∞} error small, H^m error O(R^1/2), e_σ in H^{m−2} of that order) applies unchanged as given in CORE_SLOW_PUMP_ACTUAL_REPEATED_HIGH_RECEIVER_R3.md. No bare L∞ Leray estimate.

Global Fourier ball around d of radius 1/4 receives normalized energy, enstrophy and their time derivatives converging to ∫_X corresponding periodic Fourier coefficients of V^{a(X)}. This uses exact modulation and Plancherel, disjoint centers, finite smooth coefficient-tail approximation, and actual error relative to volume R^3 as detailed previously, not windowed sampling. Signed low band nonlinear transfer is reconstructed from its exact total derivative plus known viscosity damping. With envelope plateau dominating transition, choose h small so that the strictly signed donor power windows and total positive Y,χ>1 margins of a=1 survive. Then choose finite sufficiently large R for the actual unforced solution. Physical amplitude/time conversion to ν>0 as above yields true finite-energy R³ low donor reversal while total Z′>0 and χ>1 on one history with genuine 3D initial spectrum. No assertions about global running record at every time or later signs.

## Verdict

A prescribed slow shear donor has finite fixed-datum all-time feeding; arbitrarily many finite repetitions required varying pump data. But general full NS donors can be **refed by higher modes**, while enstrophy continues growing, so that prescribed-pump bound cannot simply be substituted for an endogenous pump with regeneration. The explicit local reverse-flux witness shows how nonlinear phase and generated modes change that balance. No infinite renewal or divergent fixed-datum cumulative counterexample is constructed, and no universal donor sign or final self-braking theorem is proved. The required same-fluid cumulative budget remains OPEN; all previous J_E/A and ¾D3 reserves intact.
