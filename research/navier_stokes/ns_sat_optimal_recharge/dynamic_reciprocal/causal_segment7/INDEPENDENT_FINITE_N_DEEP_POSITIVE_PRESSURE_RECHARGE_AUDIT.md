# Independent finite-N deep positive-pressure and raw pressure recurrence audit

Audits CORE 69d00f46467fca4e22038107c357681f5bb6823e, strengthened raw pressure 39fd432f6639d83331095898e504758e2b9baf1b, and independent long finite-time whole-space transfer bc8c91666b89e63e971d51bc00cb5b19d1d22c16.

**DOKAZANO, existential finite genuine smooth 3D NS history for every prescribed finite N:** one fixed smooth compact solenoidal initial field and fixed positive viscosity along that selected history has N strict decline/recharge sequences of raw physical pressure contraction, its normalized unweighted form, weighted pressure, positively matched pressure store, and full shifted augmented store, all while actual pressure contractions positive and χ exceeds any prescribed finite threshold >1. Different N may require different data; this is not an infinite recurrence theorem or a signed cumulative lower bound.

## 1. Exact steady Euler reference and local geometry

Normalized periodic measure on (2π)^3. ψ=cos x cos(2y)+a cos(2x) cos y, a>1/4 near 1/4. Both summands have Laplacian eigenvalue −5, so v=(∂yψ,−∂xψ) has ζ_h=−Δψ=5ψ, v·∇ζ_h=0. Thus steady acceleration is curl-free and has zero spatial mean (integral v·∇v=0 by incompressibility), hence an actual periodic pressure gradient −∇p, no external force. Horizontal kinetic/enstrophy raw U_h=5||ψ||²=5(1+a²)/4, Z_h=25(1+a²)/4, c_h=5. For full 2D3C u=(v,w), w independent of vertical coordinate and solving material passive advection, full Euler horizontal dynamics and pressure independent of w. This is a genuine special class, not an assumption on generic 3D fluids.

At elliptic (0,0), ψ_yy=−(4+a)=−a_e, ψ_xx=−(1+4a)=−b_e, ψ_xy=0; A_e=[[0,−a_e],[b_e,0]], λ_e²=a_e b_e, Q_e=a_e/b_e>1 for a near1/4. At hyperbolic (π,0), ψ_yy=4−a=a_h, ψ_xx=1−4a=−b_h, ψ_xy=0; A_h=[[0,a_h],[b_h,0]], λ_h²=a_h b_h>0, λ_h→0 as a↓1/4. At either critical point v=0, differentiation of v·∇v=−∇p gives A²=−H_p; diagonal values exactly +λ_e² I_2, −λ_h² I_2 respectively. Full pressure Hess has zero vertical columns/rows. In particular signs opposite at the chosen points without an assumed pressure profile.

For g=∇w, actual material D_t g=−A^T g. Horizontal vorticity ω_h=(w_y,−w_x)=Jg where J=[[0,1],[-1,0]], and third row stretching term g·Jg=0. Since tr A=0, J^T A J=−A^T, so actual cubic j=ω·q/Z=−g·A^Tg/Z. This exact cancellation is essential: generic full 3D ||S|| is not uniformly bounded as packet radius r shrinks (vertical gradients can grow O(1/r)); use only bounded horizontal A to justify |j|≤Cρ independent of r. Pure horizontal ω_z contributes neither this stretching nor pressure contraction.

Linearized exact local covector equation at elliptic point with g(0)=e1 gives g=(cosλ_e t,(a_e/λ_e)sinλ_e t), R_e=|g|²=cos²+Q_e sin², P_e^unit=(1/2)R'_e=(a_e−b_e)g_x g_y. At hyperbolic point take a unit real eigenvector of −A_h^T with eigenvalue +λ_h; g=e^(λ_h t)g(0), E=e^(2λ_h t), P_h^unit=λ_h E. Both follow actual local stationary linearization, not prescribed replacement of full evolving packet dynamics.

## 2. Parameter hierarchy and strict ideal gaps

First fix finite N, threshold target >1, and times t_j=jπ/λ_e, t'_j=(j+1/2)π/λ_e, T_N=Nπ/λ_e. As a↓1/4, Q_e→17/8, λ_e→sqrt(17/2), λ_h→0. Hence can choose a once with
  E(T_N)−1 < (Q_e−1)/(8Q_e),
  Q_e exp(−λ_hπ/λ_e)>1.
For C_e=max|P_e^unit| (finite uniform near this limit), set
  r0=λ_h²/(4λ_e² Q_e), β=r0.
Choose a still closer if needed so β C_e≤λ_h/4. The strengthened raw choice β=r0 satisfies all original requirements. No simultaneous varying coefficients along selected history.

Initial raw packet masses m_h=η,m_e=βη, η>0 small later. Ideal raw stretching ≥η(λ_h E−β C_e)≥3ηλ_h/4 uniformly. Ideal raw physical pressure per η is
  N_p(t)=λ_h² E−λ_e² r0 R_e ≥ λ_h²(E−1/4)≥3λ_h²/4.
At alternating endpoints R_e=1,Q_e,1:
  N_p(t'_j)−N_p(t_j)
    =λ_h²[E(t'_j)−E(t_j)]−λ_e² r0(Q_e−1)
    <−λ_h²(Q_e−1)/(8Q_e).
The refill difference N_p(t_{j+1})−N_p(t'_j)=λ_h²[E(t_{j+1})−E(t'_j)]+λ_e²r0(Q_e−1)>0. These strict signed gaps precede any normalization.

Log weighting uses common large Q with m_h L_h=Q, m_e L_e=r0Q, L_j=2log(1/r_j), so strengthened raw choice β=r0 permits equal radii L_h=L_e=Q/η. Ideal normalized weighted pressure Π_b/B=(λ_h² E−λ_e² r0 R_e)/(E+r0 R_e) uniformly positive ≥(3/4)λ_h²/(1+r0 Q_e), since E≥1. Ideal weighted stretching ∫bj/B=(λ_h E+r0 P_e^unit)/(E+r0 R_e); with sufficiently small λ_h also positive uniformly (β C_e≤λ_h/4 already ensures this). At alternating extrema P_e^unit=0, set e_t=r0 R_e/E. After small raw mass limit c→5,p=P/Z→0, scaled pressure stores have endpoint models
  G(e)=(λ_h²−λ_e²e)/(2 c_h²(1+e)),
  Fmodel(e)=κ/(2 c_h²)[λ_h²/(1+e)^2+(λ_h²−λ_e²e)/(1+e)].
Both strictly decreasing for all e>0: derivative of quotient pressure is −(λ_h²+λ_e²)/(1+e)^2; derivative square term −2λ_h²/(1+e)^3. At consecutive extrema e_{t'_j}/e_{t_j}=Q_e exp(−λ_hπ/λ_e)>1, e_{t_{j+1}}/e_{t'_j}=Q_e^-1 exp(−λ_hπ/λ_e)<1. Thus both stores have strict alternating gaps. Finitely many such gaps and uniform pressure/stretching margins have positive minima (possibly tiny, allowed to depend on N).

## 3. Actual passive packets, log weights and restoration of all raw/normalized gaps

Use scalar smooth compact bumps near each point, oscillatory carrier along selected unit covector. For fixed mass m_j>0, two-dimensional change of variables makes initial gradient covariance independent of radius; choose carrier n_j large to approximate m_j g_j(0)g_j(0)^T to any prescribed relative accuracy. Leading n_j² cos² contribution and lower cross terms give this by Riemann-Lebesgue. Directions need not be integer lattice directions because bumps compactly supported entirely within cell neighborhoods prior to smooth periodic extension. Scalar mean correction changes no derivatives; each packet is passively transported in one common w. The supports remain disjoint and within shrinking critical neighborhoods on fixed finite T_N because the reference steady smooth Lipschitz flow fixes the critical points. Along initial support DΦ_t^-T converges uniformly to e^(-A_j^Tt) as radius shrinks by its variational ODE and continuous dependence. Thus actual M_j(t), P_j(t) and raw Q_j(t)=−∫packet ω_h·H_pω_h approach m_j R_j(t), m_j P_j^unit(t), and respectively +λ_h² M_h, −λ_e² M_e uniformly, to any relative tolerance by n_j first large and radii then small. Pressure variation follows actual horizontal Hess continuity. Since packets share one scalar gradient and supports disjoint, no cross-gradient term or separate injection. Raw total Z=Z_h+M_h+M_e, U=U_h+||w||² with mean-zero ||w||²≤||∇w||² by periodic Poincare (Euler passive L² conserved); both c−5 and p are O(η) uniformly, with constants dependent on already fixed geometry/T. Vertical energy can additionally shrink with small support, not needed.

On each support, ρ=|ω|²/Z, scaled x=r_j²ρ≤C uniformly for fixed chosen masses and carrier frequencies; support area O(r_j²). Exact b−L_j=log(r_j²+x/ε). The bound x|log(r_j²+x/ε)|≤C for 0≤x≤C and small r_j follows for negative logs from r_j²+x/ε≥x/ε and x|log x| bounded, and for positive logs from the uniform upper argument. Thus ∫support ρ|b−L_j|=O(1). Since exact 2D3C j=−g·A^Tg/Z and pressure contraction has bounded horizontal Hess symbol, their absolute values are bounded by Cρ independently of r. Outside both supports j and pressure numerator vanish, ρ and b bounded. Horizontal vorticity density within packets contributes only O(r_j² L_j) to weighted mass, bounded/vanishing. Consequently uniform actual expansions
  B=(Σ M_j L_j)/Z+O(1),
  ∫ b j=(Σ P_j L_j)/Z+O(1),
  Π_b=(Σ Q_j L_j)/Z+O(1).
No assumption on pointwise lower vorticity, no use of full unbounded vertical strain in O(1) bound. All actual weights use total current Z, fixed ε=1/16, one common b and centering.

The hierarchy is now explicit: fixed geometry and N give finite positive margins of N_p and G,Fmodel. Choose η small enough that Oη normalization errors preserve finite endpoint gaps and uniform signs in c,p; for raw normalized pressure use Z=Z_h+Oη, raw difference relative scale η. Choose n_j sufficiently large for orientation error below all required tolerances, relative to already fixed positive η and λ_h² (and λ_h for stretching). Then choose common Q sufficiently large for shrinking radii and O(1)/Q log remainder. The orientation errors do not automatically vanish by Q→∞ at fixed n; they were chosen beforehand small. All these choices finite. Raw pressure ZΠ0 approximates η N_p, Π0 approximates η N_p/Z, Π_b/Q approximates N_p/Z. Therefore uniform positivity and N strict gaps transfer to actual raw/normalized unweighted/weighted pressure. Weighted ratio and centered C_p/B=(∫bj)/B−p converge to required endpoint values within chosen margins; consequently G,Fmodel gaps transfer. No arbitrary choice of b at later times.

Notation correction only: Π0=(ZΠ0)/Z is already normalized by actual enstrophy, not Π0/Z. ZΠ0=−∫ω·Hess pω is raw physical contraction. Π_b=−∫b ω·Hess pω/Z additionally spatially weighted; matched z=Π_b/(2ν²c²B). No identity between their derivatives claimed from endpoint signs.

## 4. Positive viscosity, long-time whole-space transfer and simultaneous five gap sequences

For fixed prepared periodic data, actual periodic positive ν horizontal flow is exactly e^(−5νt)v, pressure e^(−10νt)p, because linear diffusion eigenmode and steady gradient nonlinear force; vertical scalar solves actual smooth linear advection-diffusion. On finite T_N these converge to prepared Euler smoothly in any required fixed lower norms: vertical difference has forcing (1−e^(−5νt))v·∇w_E+νΔw_E, high Sobolev linear transport energy plus Gronwall with smooth finite reference derivatives. Thus no general periodic NS global regularity assumed. Uniform raw stretching positive and all pressure contractions/gaps persist for sufficiently small ν. Since Y=P−νA with fixed prepared A finite, χ=UY/(ν Z²) tends uniformly to infinity; ξ=1−1/χ stays deeply active. The actual scaled stores satisfy
  ν²Pst→Π_b,E/(2c_E²B_E),
  ν²Splus→κ/(2c_E²)[(C_p,E/B_E)^2+Π_b,E/B_E].
Here νX=K/(cB)→C_p,E/(c_EB_E) because fixed datum all gradients finite, and ν²z=Π_b/(2c²B). No arbitrary joint parameter limit before fixing smooth preparation. Each positive scaled gap is bounded below; making ν small yields actual dimensional store increments ≥1.

For true ℝ³ history, apply independently verified finite-time slow-amplitude modulated Euler transfer bc8c9166 to this exact selected smooth mean-zero periodic Euler reference on arbitrary finite T_N. Use ū_L=curl[c_L a_per(x,c_Lt)] and p̃_L=c_L²p_per(x,c_Lt). Physical residual C^{m,α} O(L^-1/2+ν), L² O((L^-1/2+ν)√V), V=L³, low Leray logarithm O((L^-1/2+ν)(1+log L)); high multiplier uses noninteger Hölder not L∞. Canonical pressure gradient local Lipschitz estimate with low order-one/high order-minus-one split, smooth transport Hölder bootstrap, and actual H^m continuation as in that proof permit any chosen finite T_N, no circular global assumption. Importantly choose L sufficiently large first and ν sufficiently small fixed afterwards (or joint ν≤L^-1/2); the logarithm estimate alone would not justify fixed nonzero ν then L→∞. Constants depend on this fixed prepared reference, allowed arbitrarily large but finite. Both actual error C^{m,α}=o(1) and L²/H^k=o(√V) support full normalized moment transfer and actual pressure Hess L² convergence to p̃_L, including transition and true exterior tails. Choose ε_L=(1/16)/V fixed for each selected whole-space field, so Z_L ε_L→Z_per/16>0 and b_L actual. As independently proved, all local products and actual pressure contractions converge per-volume or normalized as appropriate.

Thus finite L then fixed ν>0 can make every strict raw/normalized pressure and stretching gap and both scaled-store gaps survive simultaneously. No errors need be uniform as N→∞ nor as ν→0 and packet radii shrink before preparation is fixed. Actual normalized A finite uniformly in these transfer choices, so choose ν sufficiently small after L to make Y>0 and χ exceed specified threshold over whole interval; pressure signs remain strict. Actual raw ZΠ0/V has the per-volume pressure gaps, multiply by same fixed V to recover unnormalized raw gaps. We conclude on this one genuine fixed history:
  ZΠ0(t_j)>ZΠ0(t'_j)<ZΠ0(t_{j+1}),
  Π0(t_j)>Π0(t'_j)<Π0(t_{j+1}),
  Π_b(t_j)>Π_b(t'_j)<Π_b(t_{j+1}),
  Pst(t_j)>Pst(t'_j)<Pst(t_{j+1}),
  Splus(t_j)>Splus(t'_j)<Splus(t_{j+1}).
All pressure quantities positive, χ>threshold>1 and Y>0 uniformly over entire finite prefix, not merely sampled. Disjoint increasing sample intervals give positive variation ≥N for both dimensionless stores after choosing ν small. No exact order of derivative sign crossings inferred, but strict endpoint differences prove actual declining and rising portions by smoothness. Pressure raw recurrence arises already from changing vorticity orientation/mass against steady reference Hess, unlike merely dividing a fixed raw numerator by varying B,c.

## 5. Scope and invariance

Optional exact amplitude-time then fixed-ν NS scaling sets common U0=U*,ν=ν*>0 and upper time cap as in independently verified bc8c9166. At fixed ν amplitude factor a=ν*/ν then space λ=Ũ0/U* gives time T_hat=T/(aλ²), arbitrarily small with ν choice; means actual established interval under common upper cap, not existence up to cap. Density ε scales covariantly under space factor λ³, fixed along each selected history but not necessarily across different N. χ,ξ, X,z,Pst,Splus invariant, and raw pressure contractions rescale by positive constants preserving signs and gaps. Initial higher norms and diagnostic constants differ across data; a bound depending on full fixed u0 and ε is not contradicted.

No assumption uniform global smoothness in whole-space transfer, no temporal pressure-only jerk sign, no full coupled signed net evaluated, no infinite fixed-datum recurrence. Earlier off/on construction and one-cycle proof are separate cases, not reused as new dissipation. This exact finite-N result refutes a universal restriction forbidding arbitrarily many finite continuously-active positive-pressure renewals solely from common energy/viscosity/time cap in the covariant diagnostic convention, but positive variation can cancel in signed sum. No new J_E/A, ¾D3. GLOBAL REGULARITY — OPEN.
