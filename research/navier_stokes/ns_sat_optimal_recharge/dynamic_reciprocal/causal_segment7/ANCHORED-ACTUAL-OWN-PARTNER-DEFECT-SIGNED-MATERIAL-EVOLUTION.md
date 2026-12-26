# Signed causal own/partner-gradient defect evolution of actual full-h K0 mixed sector
25 Dec 2026. **Exact local/material evolution and transport/boundary audit; NOT a new uniform upper bound for the whole remaining mixed source.** Keep previous closed direct and matching half-square allocations, same actual 3/4 D3. The inequality G−Q/2≥c_* O−C_* P from 6afef4d4... gives actual sufficient local favorable sector C_* P≤c_* O and outer partner-cost closure, but repeated loss/recovery of this sign is not yet controlled.

## 1. Regularized true pair equation, all pressure and viscosity retained
Use pair endpoints U=u(X+y/2),V=u(X−y/2), separation rho=|y|, n=y/rho, d=U−V,q=n·d, actual pair derivative D2=∂t+((U+V)/2)·∇X+d·∇y. The pair phase flow is divergence-free in X,y. Common translation differential L=D2−nu Delta_X. Use G_U=grad u at U endpoint, G_V corresponding, a=|G_U|²,b=|G_V|². Pressure gradient g_U=grad p at endpoint and K_U=Hess p; full p solves −Delta p=∂i∂j(u_i u_j) throughout. Let r_e=sqrt(|U|²+e²),s_e=sqrt(|V|²+e²) with e>0 and N_U=U/r_e,N_V=V/s_e. Then
S_r=Lr_e=−N_U·g_U−nu/r_e(a−|∇X r_e|²),
S_s=Ls_e=−N_V·g_V−nu/s_e(b−|∇X s_e|²).
These are the actual speed pressure and tangent-velocity viscosity, no independent variables. For actual gradient tensor with convention (G_U)_{ij}=∂_j u_i,
S_a=La=−2 G_U:G_U²−2 G_U:K_U−2nu |∇X G_U|²,
S_b=Lb=−2 G_V:G_V²−2 G_V:K_V−2nu |∇X G_V|².
Gradient reaction includes all strain/rotation products in G², pressure Hessian and full tensor-gradient dissipation. On smooth strip these follow directly from material differentiation of full NS and diffusion chain rule. e regularizes only diagnostic speed, never the underlying fluid or its pressure. At e→0 use a.e. formulas where speed>0 and distributional convex norm chain at zeros; do not discard possible viscous speed-defect measure or divide by zero. Every strictly positive regularization has exact identities.

## 2. Defect F=C P−c O and its coupled signed evolution
Define O=r_e a+s_e b, P=s_e a+r_e b. Constants c,C>0 fixed from exact half-square estimate, e.g. c=1/40,C=110000. Actual unregularized favorable criterion F≤0 is sufficient for G−Q/2≥0. For regularized diagnostic F=(C s_e−c r_e)a+(C r_e−c s_e)b, exact
LF=(C s_e−c r_e) S_a+(C r_e−c s_e) S_b
   +a(C S_s−c S_r)+b(C S_r−c S_s)
   −2nu[(C∇X s_e−c∇X r_e)·∇X a+(C∇X r_e−c∇X s_e)·∇X b].
This is full joint physical evolution, not a scalar prescribed growth law.
Pressure sector, retaining both Poisson gradient and Hessian:
P_F=−2(C s_e−c r_e)G_U:K_U−2(C r_e−c s_e)G_V:K_V
 +(c a−C b)N_U·g_U+(c b−C a)N_V·g_V.
Nonlinear gradient source:
N_F=−2(C s_e−c r_e)G_U:G_U²−2(C r_e−c s_e)G_V:G_V².
Tensor-gradient diffusion:
V_tensor=−2nu[(C s_e−c r_e)|∇X G_U|²+(C r_e−c s_e)|∇X G_V|²].
Speed diffusion:
V_speed=nu[(c a−C b)(a−|∇X r_e|²)/r_e+(c b−C a)(b−|∇X s_e|²)/s_e].
The remaining V_cross is precisely the last mixed gradient line in LF, not bounded by separate absolute values here. F>0 does not imply each coefficient C s_e−c r_e,C r_e−c s_e nonnegative; even when both nonnegative, speed and cross terms and actual pressure remain signed. Therefore not all gradient and speed diffusion terms reduce F. No universal forced restoration of local favorable sector.

Exact sum/difference identity:
O−P=(r_e−s_e)(a−b), O+P=(r_e+s_e)(a+b).
L(O−P)=(r_e−s_e)(S_a−S_b)+(a−b)(S_r−S_s)−2nu∇(r_e−s_e)·∇(a−b);
plus analogue with sums. On O>0,
L(P/O)=[LP−(P/O)LO+2nu∇X O·∇X(P/O)]/O.
Use only undivided defect at zeros, and ratio only where O>0. No monotonicity of either ratio or defect. For fixed even shell kernel k(y) with mass m_k, ∫dxdy k(P−O)=−2⟨r_e,(m_k I−k*)a⟩ in full-space pairing (constant e cancels). This is a true speed/gradient covariance, not a nonnegative quadratic form; no sign inferred from nonnegative multiplier. Direct absolute covariance estimate |r−s||a−b|≤|d||δG|(|G_U|+|G_V|), giving Cr_j² Z^1/4 A^5/4 by Hölder, not an all-shell uniform bound from existing clocks.

## 3. Material moving interfaces and positive part, exact signed telescope
For any convex smooth approximation phi of positive part,
L phi(F)=phi′(F) LF−nu phi″(F)|∇X F|².
As phi→F_+ interpret last term as nonnegative level measure (when meaningful delta(F)|∇X F|²), never turn it into additional D3. For nonnegative shell kernel k(t,rho), independent X, pair material incompressibility and integration by parts on smooth strips:
d/dt ∫ k F_+ =∫ k 1_{F>0} LF −nu ∫k delta(F)|∇X F|² +∫ (k_t+q∂rho k) F_+.
Dk includes moving record/adaptive shell selectors and actual radial geometry. If k includes radial orientation tensor then Dn=d_perp/rho also enters; present own/partner defect scalar kernel has none. If also applying actual amplitude/gradient selector θ(t,X,y), use smooth approximation and retain all terms:
L(θ phi(F))=θ Lphi(F)+phi(F)Lθ−2nu∇X θ·∇X phi(F).
Integrating k includes same Dk term multiplied θ. For thresholds θ=θ(w,L(t),other variables), full material derivatives of all variables and thresholds enter Lθ along with actual diffusion, and all interface measures/flux are included through smooth approximation. The original source partitions (previous closures) did not differentiate masks; introducing a new stock would therefore require these boundary terms, not automatic zero. No physical loss is inferred from crossing an artificial mask. No claim sign of level-selector flux. All identities follow on e>0 and finite shell/smooth-strip cutoffs, with distributional limits only when the corresponding original integrals exist and no unjustified division.

## 4. Remaining dynamic obstruction
This gives exact joint pressure, gradient production, mixed diffusion, physical transport and geometric boundary evolution for the quantity deciding local favorable own/partner sector. However neither G:K and N·g terms nor signed speed coefficients/cross gradients satisfy a cumulative upper bound here. Known energy or weighted palinstrophy alone do not automatically control unweighted ∫F_+ across all shrinking residual shells; previous clipped gradient and adaptive subshares remain valid but independent. In particular cannot assume pressure decreases F or that later gradient concentration restores F≤0. No new proof of whole low-w residual, no extra reserve, no global regularity claim. This is a complete evolution identity suitable for actual NEMESIS reconstruction and CORE adversarial tests of pressure/strain/viscous and selector interfaces, not an unproved bound relabeled as closure.
