# Independent co-located Fisher audit and actual scaled-time orthogonal curvature response

Audited CORE commits 4ac4e166377d41c9bd8e8419c085171892319d89 (co-located negative) and ae1ea5716b89be3e8234cab50175ca2a2a5d3b78 (orthogonal positive). Status: PROVED local examples with both signs of full J', and new actual scaled-time persistence of the orthogonal positive leading response for every fixed rescaled time interval. No uniform long-time or same-datum recurrence theorem. No new J_E/A or D3 spending.

## 1. Independent audit of co-located field

CORE's cross-section uses Ψ=sxz ξ(r), planar flow U=(−Ψ_z,0,Ψ_x), y-velocity −Bgδ(x)φ(z)+h(r), where gδ'=wδ, gδ compact and ∫gδ=0. On shear support ξ=1,h constant, U=(-sx,0,sz), actual ω=(Bgδφ',0,−Bwδφ). Exactly q=(−sω_x,0,sω_z), because its y-component ω_x ∂x V_y+ω_z ∂z V_y cancels pointwise. Thus actual P density=sB²(wδ²φ²−gδ²φ'²); broad φ makes Dδ=∫(wδ²φ²−gδ²φ'²)>0 uniformly. Positive net on plateau away very smallest x can be ensured by s>(9/4)ν/x1². No claim local net input near x→0; there is positive stretching and compensating diffusion in the same contiguous concentration.

The radial helper h is constant on shear core, h' nonzero across closed strain transition annulus, then disjoint flat correction support enforces ∫r h dr=0. In the annulus its transverse curl screens possible simple zeros of planar ω_y. Outside strain-transition region radial helper curl has flat zeros. It is not a remote growing packet. Its finite energy and fixed closure terms can be made negligible relative to B² core terms, not set identically zero. Cross energy with constant h vanishes because ∫gδ=0.

Exact vector potential A_vec=(z k(r),Ψ,B fδφ−xk(r)) with k(r)=r^-2∫_0^r t h(t)dt: curl_y=−Bgδφ+2k+rk'=−Bgδφ+h, curl_x=−Ψ_z,curl_z=Ψ_x. k compact and smooth at origin (h constant), so actual u_L=curl(H(y/L)A_vec) exactly compact solenoidal. All deviations from leading H V carry 1/L derivatives; finite L fully 3D. Fixed δ,η then large L gives U,Z,A/L limits with I2, P/L with I3 exactly as CORE. Choose broad φ, fixed large s, then fixed large B, giving strict positive Y/Z and χ>1 uniformly in small δ for leading moments. Closure finite and independent of δ,B per chosen s,h. No separate growth reservoir.

Leading pressure trace depends only planar U because A_mat middle column zero; derivatives of shear y-velocity cannot enter trace pairing there. Under Fourier rescaling k_y=κ/L, Hessian multiplier −k_i k_j/(k_x²+k_z²+κ²/L²) converges a.e. to planar multiplier on source H² times planar trace, with domination by bounded symbol. Thus normalized L² Hessian converges to actual planar pressure Hessian times H²; no positive minimum wave number, no L∞ Leray. Fixed planar source smooth compact; Hessian bounded by kernel local cancellation and decay. Finite-δ corrections converge in normalized L². Mixed F divergence reduces exactly to H_pω+2νΣ(∂j∂ℓu_i)(∂ℓω_j) by divω=0; derivatives needed there uniformly bounded in leading cross-section as δ→0 (only ω'' singular, not ω' or ∇²u).

Fisher quotient majorant from actual R2=B²(gδ² φ'²+wδ²φ²), |∇ω|²=B²(2wδ²φ'²+wδ'^2φ²+gδ²φ''²) is
 |∇ω|⁴/R2≤C B²[wδ² φ'^4/φ²+wδ'^4φ²/wδ²+gδ²φ''⁴/φ'^2].
Flat zeros of φ,φ',wδ chosen in construction make the quotients integrable, at most log from cusp in second term; no assumption gδ nonvanishing. All transverse small-profile omissions in ratio asymptotic controlled by these majorants and |∇²ω|², with log coefficient ∝H²φ². Thus ratio tends9 under ordered δ then L choices. Centered T negative log² on fixed central plateau cusp from actual w'' curvature with log(R+η)−μ≤3log x+C, where μ bounded; other leading non-Hess T L¹ bounded and log weights give O(log), g² O(log), Fisher strain bounded, negative Hess log retained. Full J′ negative for sufficiently small finite δ then sufficiently large finite L. This proves actual co-located negative local example. Scope: leading 2D3C cross-section is a construction tool, not a purported general reduced flow; finite L is genuinely full 3D with actual pressure.

## 2. Positive orthogonal curvature audit and actual local overlap

Fix such a finite compact base u0. W0=b(ρ0)−∫ρ0 b(ρ0), b=log(1+ρ/ε) (equivalent to log(ρ+ε)+constant). Since nonconstant normalized density, W0>0 on some nonzero open patch. Stronger co-located active patch as CORE: broad φ suppresses gδ²φ'^2 contribution, factorized w²φ² and H² weighted log means have nonpositive transverse contributions for φ,H≤1, and w² weighted log mean strictly below log max w². Large B makes annular closure normalized mass negligible. For sufficiently small δ and large finite L the strict gap at interior maximum w0 persists with η=δ³ relative B². At finite H=φ=1 plateau field is exactly cross-sectional, w'=0 at an interior max, and local raw net input=sB²w²>0 there. Thus cutoffs can be supported inside actual positive W and positive raw local net patch. This is not implied by global P>0 alone, but is established by this constructive gap and plateau.

Take unit constant k not parallel to ω0 on patch, β=ζ(k×ω0) smooth compact nonzero, β⊥k and β⊥ω0 pointwise. v_K(0)=curl(K^(-7/2)β sin(Kk·x)), u_K(0)=u0+v_K(0), ε fixed positive at base for all K derivatives. Exact expansions:
 v_K=K^(-5/2)(k×β)cos + K^(-7/2)curlβ sin;
 δω_K=+K^(-3/2)|k|²β sin+O(K^(-5/2)),
 Hessδω_K=−K^(1/2)|k|²β sin k⊗k+O(K^(-1/2)).
K unit gives coefficients written by CORE. Leading amplitude cross ω0·β=0, so R_K=|ω_K|²→R0 C² at t=0. All lower norms and Fisher ratio continuous, actual χ,Z' and local net patch persist at initial time; H_p bounded by Riesz products of actual tr(A²) difference. Thus J′/K→(ν²|k|⁸/Z0)∫W0|β|²>0 from centered higher viscous curvature; all other terms bounded. This is an actual sign reversal compared to the unperturbed negative J′ example, no remote energy.

## 3. New actual scaled-time proof, not only initial derivative

Let u⁰(t) be the actual smooth base NS solution. For sufficiently large K, actual NS u_K(t) exists on a common short interval [0,T0] with uniformly bounded H² norm: initial perturbations satisfy ||v_K(0)||H²=O(K^-1/2), ||v_K(0)||H³=O(K^1/2). The standard local mild construction in H² uses H² algebra in 3D and one heat derivative bound ||e^{νtΔ}P div F||H²≤C t^-1/2 ||F||H²; choose T0 by common bound. Difference v_K=u_K−u⁰ has ||v_K||C H²=O(K^-1/2) by the same contraction/difference estimate for sufficiently small fixed T0. For each finite smooth datum higher Sobolev persistence gives classical solution on the needed interval. No uniform future high norms assumed.

Fix finite T>0, τ=K²t, 0≤τ≤T (within T0 for large K). Difference equation
 v_t−νΔv=−P[(u⁰+v)·∇v+v·∇u⁰].
H² algebra gives ||RHS||H²≤C (||v||H³+||v||H²), where common ||u_K||H² and smooth base H³ bounded. Mild H³ estimate with one derivative kernel O((t−s)^-1/2+1) implies
 sup_{t≤T/K²}||v(t)||H³≤C K^1/2 + O(K^-1)sup||v||H³+O(K^-3/2),
so absorb and obtain O(K^1/2). Therefore actual Duhamel remainder relative to heat satisfies, uniformly for τ≤T,
 ||v(t)−e^{νtΔ}v(0)||H³=O(K^-1/2),
 ||v(t)−e^{νtΔ}v(0)||H²=O(K^-3/2).
The latter uses integration without derivative loss on H² forcing O(K^1/2) over duration O(K^-2).

For smooth compact profile f and fixed m, the Fourier shift estimate at τ≤T is
 ||e^{ντK^-2Δ}(K^-γ f e^{iKk·x})−e^(−ντ|k|²)K^-γ f e^{iKk·x}||H^m≤C_{f,T,m}K^{m−γ−1}.
It follows from shifted multiplier difference bounded by C_T(|ξ|/K+|ξ|²/K²), polynomial Fourier weights and rapidly decreasing profile Fourier transform. Apply to leading v_K(0) with γ=5/2, m=2,3, absorb original lower term γ=7/2. Then
 ω_K(t)=ω⁰(t)+γ_K(τ,x)+e_K(t,x),
 γ_K=e^(−ντ|k|²) K^-3/2 |k|²β sin(Kk·x),
 ||e_K||H²=O(K^-1/2), ||e_K||H¹=O(K^-3/2),
uniform τ≤T. By interpolation H^(7/4), ||e_K||L∞=O(K^-3/4) (H^(7/4) embeds in L∞); gradient L⁴ O(K^-1/2) via H¹ embedding of gradient. γ_K has L∞ O(K^-3/2), gradient L∞ O(K^-1/2), Hessian L² O(K^1/2), fixed compact support.

Critical scalar cancellation survives actual time evolution, not only initial snapshot. Expand R_K(t)=|ω⁰(t)+γ_K+e_K|². The cross ω0·γ_K is identically zero. Base ω⁰(t)−ω0 is O(t) in H², and γ_K H²=O(K^1/2), so base change cross H² negligible (H² algebra). Cross γ_K e_K second derivative with Hessγ_K times e_K is O(K^1/2 K^-3/4)=O(K^-1/4) in L²; the other product derivatives are smaller by pointwise small γ_K,∇γ_K and e_K H². Base/e cross H² small, self squares γ_K² H²=O(K^-1), e_K² H² small. Therefore R_K(t)→R0 in H² uniformly for τ≤T, also L∞, grad L⁴, Hess L². Z_K(t)→Z0 by ω lower norm convergence, and ρ_K L¹ converges by ω L² convergence. At fixed ε>0 this yields uniform convergence of scalar regularized Fisher N,D integrals (write grad log and Hess log explicitly with denominator≥ε), and of centered weight W_K uniformly in space. Thus ratio>8 persists for this entire scaled interval. Lower derivatives q,∇q,∇ω and physical norms converge via leading packet + remainder; Y,χ remain positive. No claim that a uniform physical time independent K is available for all these signs.

All lower terms of full J′ uniformly bounded on this scaled interval: ∇u differences small in L∞ (H² for gradient of remainder), ∇²u and ∇ω differences small in L²/L⁴ via H¹ remainder and explicit leading packet; q,∇q similarly; pressure Hessian L² converges by Riesz boundedness and tr(A_mat²) differences L² (A uniformly bounded L∞). Weighted pressure pairs bounded with ω L∞ and L²; mixed F divergence uses only actual ∂²u and ∂ω. Fixed ε and scalar R convergence bound C,g,Fisher strain and Hess-log terms uniformly. The only growing term is centered higher curvature:
 Hessω_K=Hessω⁰(t)−K^1/2 |k|² e^(−ντ|k|²) β sin k⊗k + O_{L²}(K^-1/2).
Consequently using weak sin² averaging on compact W0β², uniform W_K→W0, and all other terms subleading,
 lim_{K→∞} J′[u_K(τ/K²)]/K = c_* exp(−2ν|k|²τ), uniformly 0≤τ≤T,
 c_*=(ν²|k|⁸/Z0)∫W0|β|²>0.
Thus for large finite K the full signed J′>0 throughout an actual interval of length T/K² while χ>1, Z′>0, ratio>8. Exact time scaling gives positive impulse
 ∫₀^{T/K²}J′ dt = (c_*/K)∫₀^T exp(−2ν|k|²τ)dτ + o(K^-1).
The large instantaneous positive response is real, but its integrated size is small at this scale. This follows full NS Duhamel, not frozen or linearized trajectory. It does NOT prove that J′ later reverses, or that infinitely many impulses of one fixed datum are summable/non-summable. K-indexed fields are different data.

## 4. Actual orientation vs scalar amplitude curvature

For a=|ω|>0,n=ω/a, B_ij=∂i n·∂j n, K_ij=(I−nnᵀ)∂ij n, exact
 |∇²ω|²=Σ_ij (a_ij−a B_ij)² +Σ_ij|a K_ij+a_i n_j+a_j n_i|².
Scalar Hess logρ only sees a. Actual material equations:
 D_t a=aℓ+ν(Δa−a|∇n|²),
 D_t n=(I−nnᵀ)Sn+ν[Δn+|∇n|² n+2∇log a·∇n],
 ℓ=nᵀSn, since Ω_rot n=0.
For n_i=∂i n, differentiate using [D_t,∂i]=−A_ji∂j:
 (D_t−νΔ−2ν∇log a·∇)|∇n|²
 =2Σ_i n_i·(∂i S)n+2Σ_i n_i·(S−ℓI)n_i−2Σ_ij S_ij(n_i·n_j)
   +4νΣ_ij (∂ij log a)(n_i·n_j)+2ν|∇n|⁴−2ν|Hess n|².
Actual pressure enters S and its derivatives, all terms signed. These local directional formulas only on a>0; near zeros use polynomial ω equation or controlled cutoffs. The vector curvature can therefore temporarily feed the positive-centered higher term while scalar amplitude Hessian stays almost unchanged. This is a true dynamical obstruction to universal compensating sign, even locally on growing full 3D fields. The fast viscous factor explains its short scale in the constructed family, not a general cumulative theorem. GLOBAL REGULARITY — OPEN.
