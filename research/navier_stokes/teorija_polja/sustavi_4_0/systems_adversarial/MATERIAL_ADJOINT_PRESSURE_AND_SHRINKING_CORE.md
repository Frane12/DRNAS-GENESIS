# DRNAS — material adjoint, pressure work and shrinking core
30 Dec 2026. **Exact identities and necessary local conditions; global regularity OPEN.** No new reserve, no use of 3/4 D3, no change of forcing, no independent choice of pressure. Novelty relative to the literature has not been established.

## 1. Scope and audit of the supplied note
Work on a smooth finite-energy unforced R^3 history on [a,T), ν=1 by the usual time/velocity normalization, with the canonical pressure from Riesz transforms, and a suitable weak extension to the terminal point for CKN. Write U=||u||_2², Z=||∇u||_2², e=|u|²/2, H=p+e. U≤U(a), ∫Z≤U(a)/2. Fix x_* and T; neither is changed between measurements. Set τ=T−t, r=|x−x_*| and
Φ(t,x)=erf(r/(2√τ))/r = 4π∫_τ^∞ (4πh)^(-3/2) exp(−r²/(4h)) dh.
At r=0 take the continuous limit. Direct calculation gives (∂t+Δ)Φ=0, 0≤−rΦ_r≤Φ, |Φ_r|≤r^(-2), Φ≈(√τ+r)^(-1). Sphere flux ∫_{S²}u_r dσ=0 by incompressibility. Local energy:
EΦ(b)+∫_a^b∫Φ|∇u|²=EΦ(a)+F(b),
F(b)=∫_a^b∫Φ_r u_r(H−bar H).
On finite smooth prefixes use spatial cutoffs: e is L¹, and H u is L¹ since ||p||_{3/2}≤C||u||_3². Cutoff errors vanish. At a singular terminal point, CKN requires a positive limsup of l^(-1)∫_{Q_l}|∇u|². If ∫Φ|∇u|² were finite this quantity would tend to zero by absolute continuity, because Φ≥c/l on Q_l. Thus F(b)→+∞. This is a local necessary condition, not a proof of global regularity.

The supplied "DRNAS_Novije_metode_i_dotok" note's (1), Gaussian (4) and (5) check algebraically. In self-similar variables the Gaussian identity follows by integration by parts:
E'+G+E=−½<d h_perp>_g, and G−<|Ω|²>_g=<d²>_g/4−E.
Completing the square gives (5) with the pressure/kinetic covariance sign retained. If the true rescaled PDE has additional forcing f, add 4<V·f>_g on the right, and keep the endpoints. Periodicity is not imposed on arbitrary histories. Equation (6) follows from the actual Bernoulli identity and Green's formula with the nonzero Dirichlet boundary term. In particular after periodic integration ∫Ψ w_s=∫w|Ω|²+boundary/eigenvalue terms; the signs are as in (7) under its decay and repeat hypotheses. No unconditional period or eigenvalue control for arbitrary history is inferred.

Independent check of p.7's exact periodic example: integrate on Gaussian y-grid [-11,11]^3, 72 midpoint nodes per axis, using the directly differentiated full-pressure polynomial u_t, not the claimed closed forms. E'(a=24,sign=−/+): −26.788978434, −331.922902119; a=36: +111.362630597, −918.464361841. Largest Gaussian energy residual 5.19e−11, Hessian/vorticity residual 1.33e−10, closed-form difference 1.07e−10 (finite quadrature and tails, not interval certification). This reproduces the signs and values of the note but only on the stated periodic initial field. A full continuous record has not been certified.

External primary check: Pineau–Vicol arXiv:2607.09619v2, Proposition 9.5 explicitly permits suitable weak solutions with their stated local Type-I bound. Its contrapositive gives a fixed rescaled radius K and positive m with ∫_{B_K}|Ω|²≥m for every sufficiently late s at a singular point. Thus the note's logarithmic lower bound for F is correct in that scope. Its global generalized applications must not infer the Type-I assumption. See https://arxiv.org/html/2607.09619v2#S9 ; CKN https://doi.org/10.1002/cpa.3160350604.

## 2. A rigorous shrinking core localization of the signed flux (all configurations)
For any measurable R(t)>0, split the same flux exactly into r≥R and r<R. In the latter use p=p_near+p_far with p_near=R_i R_j(1_{r≤2R}u_i u_j) and p_far=R_i R_j(1_{r>2R}u_i u_j). The pressure is still the actual full pressure, including the spatial distribution. This split is at the level of contracted flux only: no derivative of R is dropped from a storage law.

External receiver:
|F_out'(t)|≤C R(t)^(-2)||u||_3³ ≤ C R(t)^(-2) U(a)^(3/4) Z(t)^(3/4).
Here each sphere permits removal of its mean H without altering the integrated flux, and the Riesz bound controls p. In the core the remote pressure satisfies |∇p_far|≤C U(a)/R^4 by differentiating its off-support kernel, so |p_far(x)−p_far(x_*)|≤C r U(a)/R^4. The pressure constant has zero radial flux. Hence
|F_far,in'(t)|≤C U(a)^(3/2) R^(-7/2)
using ||u||_2≤√U(a) and ∫_{r<R}r²|Φ_r|² dx≤4πR.

For instance choose R(t)=R_0 (1+Z(t)/Z_ref)^(-1/8), with fixed positive reference Z_ref and length R_0. Then R^(-2) Z^(3/4) ≤ C_ref (1+Z), and R^(-7/2) ≤ C_ref (1+Z)^(7/16). Both integrated absolute costs are finite by ordinary energy on the finite interval. Alternatively R=R_0(τ/T)^α for 0<α<1/8: Hölder requires ∫R^(-8)<∞, while ∫R^(-7/2)<∞ also holds. This second choice shrinks independently of Z.

**Necessary for every terminal singular point:** for any such cutoff,
F_core(b)=∫_a^b∫_{r<R(t)} Φ_r u_r (e+p_near−overline(e+p_near)) → +∞.
The exterior receiver and long-distance pressure donor both have a finite absolute price in this SAME identity. They cannot be counted again. This is not a universal bound on the remaining inner work. In particular the paid cutoff scale is generally much larger than √τ.

## 3. Exact angular decomposition of the unpaid core
On each sphere set m_u(r)=bar u (Cartesian components averaged), h=e+p_near−overline(e+p_near). Then u_r=n·m_u+n·(u−m_u). The first term pairs only with the degree-one spherical harmonic of h. Define F_dip as its signed integral with Φ_r, F_def as the rest. No assumption of cancellation or absence of sweeping. Spherical Poincare (first nonzero eigenvalue 2) gives ∫|u−m_u|²≤r²/2∫|∇_tan u|².
Consequently
|F_def'(t)| ≤ (G_tan(t) A(t)/2)^(1/2) ≤ ½ G_tan(t)+¼ A(t),
G_tan=∫_{r<R} Φ|∇_tan u|² ≤ ∫Φ|∇u|²,
A=∫_{r<R} (r² Φ_r²/Φ)|h|².
The last coefficient ≤Φ. Insert this inequality into §1 with the finite absolute errors of §2:
EΦ(b)+½∫_a^b∫Φ|∇u|² ≤ C_data + F_dip(b)+¼∫_a^b A.
Thus an upper bound along a subsequence for the combined signed dipole plus angular variance implies local regularity. At a singular point it necessarily diverges. Both terms belong to the same original flux; they are NOT additive independent budgets. The dipole cannot be discarded (constant velocity component on a sphere is not controlled by its angular derivative). This supplies a precise two-channel audit of a core's pressure/kinetic misalignment. It does NOT prove the upper bound.

## 4. Different representation of the very same energy: material pressure alone
The new useful connection to viscous Lagrangian ancestry. Fix a<b<T. Let X_{t→b}(x) be the actual forward stochastic flow with drift u and diffusivity 1:
dX=u(s,X)ds+√2 dB_s, X(t)=x.
The same Brownian noise for all starting x gives a volume-preserving random flow on every smooth prefix because div u=0. Define
ψ_b(t,x)=E[Φ(b,X_{t→b}(x))].
This is the actual backward advection-diffusion test, satisfying (∂t+u·∇+Δ)ψ_b=0, ψ_b(b)=Φ(b). It is not a free profile or a frozen local eigenfunction. No pressure or velocity is modified. ψ_b≥0.

For e_t+u·∇e−Δe=−|∇u|²−u·∇p, multiply by ψ_b, obtaining exactly
EΦ(b)+∫_a^b∫ψ_b|∇u|² = ∫ψ_b(a)e(a) + P_b,
P_b=−∫_a^b∫ψ_b u·∇p.
Equivalently P_b=∫p u·∇ψ_b, on the smooth finite prefix. Advection is represented by the actual weight rather than dropped. The fixed-heat flux and material pressure work are alternative representations, NOT two expenditures of energy.

Uniform initial bound: for every realization X_{a→b}, change variables by its volume-preserving map.
∫ Φ(b,X_{a→b}(x)) e(a,x) dx ≤ 2π ||e(a)||_∞ + ||e(a)||_1
(split the terminal variable ball of radius 1 and its complement, Φ≤1/r). Independent of b even if future derivatives grow. Likewise Jensen and volume preservation give ∫_B ψ_b²≤4π R for every ball B of radius R (the largest integral of r^−2 over this volume is the centered ball). This yields an absolute bound C U(a)^(3/2)R^(-7/2) for the part of material pressure work from sources outside 2R tested inside R, as in §2. No claim that all material exterior receivers are already paid.

A useful universal upper bound also holds:
||ψ_b(t)||_∞ ≤ C/√(T−t).
Indeed the positive scalar incompressible drift-diffusion evolution has L¹ contraction and L² energy dissipation without the drift. Nash's inequality yields L¹→L² norm C(b−t)^−3/4; duality for the adjoint, which has the same dissipation, yields L²→L∞, so L¹→L∞ ≤C(b−t)^−3/2. Split the terminal datum at radius √(b−t): inside its L¹ norm ≤C(b−t), outside its L∞ norm ≤(b−t)^−1/2. Also maximum principle gives ψ_b≤(π(T−b))^−1/2. Take the smaller bound. This controls the upper peak but by itself gives no lower bound for material density near the prospective singular core.

## 5. A pressure-only necessary condition with a true transport gate
Suppose there is a uniform probability p0>0 and K0<∞ such that, for t sufficiently late, x near x_*, t≤b<T,
Pr{|X_{t→b}(x)−x_*| ≤ K0 (|x−x_*|+√(T−t))} ≥ p0 .
Then ψ_b(t,x)≥c(p0,K0) Φ(t,x) there, because Φ(b)≈(|X_b−x_*|+√(T−b))^−1.
This confinement is a statement on actual diffusing material histories, not on independent time slices.

A sufficient hypothesis for that gate is the local speed bound |u(x,t)|≤M/√(T−t) on a fixed ball B_{r0}(x_*) for late t. Start in B_{r0/2}. On the event sup_{t≤s≤b}|B_s−B_t|≤L√(T−t), whose probability is uniformly positive by Brownian scaling (b−t≤T−t), the stopped drift displacement is ≤2M√(T−t), and the Brownian displacement ≤√2 L√(T−t). For late enough t their sum is <r0/2, so the path does not exit the ball and the claimed gate follows. Only a local bound is needed. A uniform cumulative displacement bound in the same stopped ball suffices as well.

**Theorem (conditional on confinement, not on monotonicity).** At a singular terminal point satisfying this gate, P_b→+∞. Proof: CKN forces ∫Φ|∇u|²=∞ and outside any fixed ball the Φ-dissipation is bounded by the ordinary energy; the uniform comparison therefore forces the material weighted integral in §4 to grow without bound as b→T. The initial storage is bounded independently of b, and the terminal storage is nonnegative. So the pressure must deliver unbounded signed work into the material/diffusive test. Conversely, an upper bound on P_b along any subsequence excludes a singular point under the gate.

Under the stronger local Type-I bound of Pineau–Vicol and the suitable-solution hypotheses, their Proposition 9.5 gives ∫_{B_{K√τ}}|ω|² ≥m/√τ at every sufficiently late t at a singular point. Since |ω|²≤2|∇u|² and ψ_b≥c/√τ in this core, the preceding calculation sharpens to P_b≥c' log((T−a)/(T−b))−C. This is a signed pressure-work price in the SAME local energy, not a reserve. In an unrestricted Type-II situation the lower material-density gate remains open; a failure of the gate is not proof of singularity. For all configurations §2 remains valid independently.

Physical test with zero pressure: exact periodic advecting shear u=(e^(-t)sin(y−10t),10,0). Choose terminal b=.1 and normalized Gaussian (y marginal variance 2ε, ε=.03, center y=0). Heat-only backwards weight has center 0 and variance 2(ε+b−t); true adjoint weight's y marginal has center −10(b−t). Gaussian expectation gives at t=.05:
heat-only E'_fixed=+2.13450850775068 from convection +2.76442917267336 and loss .629920664922681;
actual material E'_mat=−.315704731253282, exactly its weighted viscous loss, with P=0.
One full NS shear, same viscosity and terminal test, no forcing. It illustrates how motion can produce apparent local energy amplification while actual transported energy cannot grow without pressure. Periodic example only; not a claim about R^3 finite energy.

The §4 weight and the previous material vorticity martingale use the same flow geometry. For each b, the backwards shared-noise deformation M and vorticity Y=Mω have E|Y_h|²=|ω(b)|²+2 E∫|M∇ω|². Integration against Φ(b,x) gives a genuine terminal-core ancestry variance identity; do not identify M∇ω with ∇u or sum it as new dissipation. Future useful work: determine whether the vorticity histories furnishing this variance correlate with the pressure histories in §4; the global causal inequality is not established.

## 6. Next audit targets
CORE: independently verify §2 and the Nash bound and stopped-flow comparison, and look specifically for an actual-pressure upper bound on P_b, not a bound for absolute pressure alone. Retain the exact source localization and angular dipole separately.
NEMESIS: on existing full histories fix x_*,T. Evaluate F_core, F_dip, A, and the true adjoint ψ_b for a sequence of b, including negative contributions and numerical residuals. Record lower density near each core, the initial storage and P_b, not merely pointwise maxima. Brownian sampling must use a variance and discretization estimate; alternatively solve the backward scalar linear parabolic PDE driven by the recorded forward full field, with rigorous interpolation/time error if claiming certification. Test the zero-pressure traveling shear against the two weights before hostile full fields. This is a diagnostic program, not an already completed numerical campaign.
GENESIS: for nonconfining branches return to unconditional signed F_core. A useful closure would bound the one remaining inner signed balance along any subsequence at each possible singular point. Do not equate Type I with the earlier global I/J classification. No cutoff or density gate is assumed universal.
