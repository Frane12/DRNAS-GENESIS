# Full NS pressure event certification: exact initial carry, native coefficient moments, and quantitative four-decimal obstruction

25 December 2026. **Actual rigorous start from t=0 for the original periodic axial datum, explicit continuation/error algorithm, and a rigorous coefficient-moment audit of the actual native N192 checkpoints. No history reset or four-decimal event certificate.** The exact original requested target is |f″|≤297 with velocity/pressure/particle diagnostic error ≤.001 on [.58,.59], f the *raw* pressure contribution B_p, to prove strict T∈(.58835,.58845). R_rem remains open; ¾D₃ untouched. Neither numerical agreement nor Palinstrophy tail is silently promoted into an error estimate.

## 1. Exact conditional four-decimal arithmetic

From actual accepted native spatial-N192 trace (run 51829975199, job 160236293594): numerical f̃(.58)=0.9556825350480774, f̃(.59)=−0.18519732824164148. Define the two exact rational target times .58 and .59; any sample-grid time discrepancy must be included in the eventual error. These decimal display values are not exact continuum rates.

For any actual C² f on [a,b]=[.58,.59] with |f″|≤M and endpoint errors ε_a,ε_b, its linear interpolant L from numerical values satisfies
|f(t)−L(t)|≤M(t−a)(b−t)/2+[(b−t)ε_a+(t−a)ε_b]/(b−a).
Also the true secant averages f′; hence
f′(t)≤s̃ + M[(t−a)²+(b−t)²]/[2(b−a)]+(ε_a+ε_b)/(b−a)≤s̃+M(b−a)/2+(ε_a+ε_b)/(b−a).
With M=297 and ε_a=ε_b=.001, exact rational bounds give
- f(.58835)≥2363063952669/1250000000000000000 = +0.0000018904511621352;
- f(.58845)≤−6769963352168817/1250000000000000000 = −0.005415970681735054;
- f′≤−7025186645560743/62500000000000 ≈ −112.402986328972 on the entire bracket.
Thus **if** these hypotheses are certified, there is a unique transverse zero in the strict rounding bin for .5884. No need to fit a root. The left margin is only 1.89×10⁻⁶; for error .001 the allowable curvature ceiling is ≈297.27442586, and for M=297 the allowable endpoint error is ≈.00100189045. Therefore no empirical error estimate can substitute here. The original task requires proving the stated two hypotheses, not just this arithmetic. The exact regression validates these inequalities separately.

## 2. Analytic Fourier a posteriori carry, full projected residual

Use complex Fourier coefficients on the 2π-periodic cube (mean normalization). For σ≥0, integer m≥0, r(k)=|k|₁, define
||u||_{σ,m}=Σ e^{σr(k)}(1+r(k))^m ||û(k)||₂.
The scalar weight is submultiplicative by r(k+l)≤r(k)+r(l) and 1+r(k+l)≤(1+r(k))(1+r(l)). Real symmetrization and full modewise Leray orthogonal projection contract this norm. For divergence-free inputs the convolution of P[(u·∇)v] is equivalently divergence of the full tensor: each coefficient ≤|k|₂ Σ||û(p)||₂||v̂(q)||₂. Thus the heat semigroup bound
||e^{ντΔ}B(u,v)||_{σ,m}≤(2ντ)^−1/2 ||u||_{σ,m}||v||_{σ,m},
using x e^{-x}≤1 for x≥0; B=P(u·∇v). This is not a cutoff estimate. All output modes count.

Let v(t) be the actual chosen solenoidal real Fourier-polynomial center on [a,a+h], full residual r_v=v_t+B(v,v)−νΔv. For exact true NS solution u from the original history, e=u−v satisfies
e_t=νΔe−B(v,e)−B(e,v)−B(e,e)−r_v.
Assume inherited E_a bounds ||u(a)−v(a)||_{σ,m}, V bounds ||v||_{σ,m}, and R_int bounds ∫||r_v||_{σ,m}. On a proposed barrier E≤δ, mild form gives
sup ||e||≤E_a+R_int+√(2h/ν)(2Vδ+δ²).
If right side is strictly <δ, finite Galerkin approximations (containing center support) obey this same uniform estimate, and compactness/uniqueness gives the true smooth solution on this slab in the chosen positive analytic radius. Equivalently for an already smooth solution, continuity gives the same bootstrap. The positive analytic radius supplies all local regularity needed for continuation; there is no assumption of a global solution. For σ=0 use sufficiently high m (e.g. m≥5) for smooth enough regularity and pointwise estimates. A conservative explicit safe step when R_int≤hR and E_a≤δ/4 is
h≤min(δ/(4R), ν/[32(2V+δ)²]);
then the nonlinear term ≤δ/4 and the right side ≤3δ/4. Use exact rational inequalities; no floating exponential is needed for this particular step.

If radius shrinks instead (m=0), put E_j=Σ r(k)^j e^{σ(t) r(k)}||e_k||₂, V_j similarly. The Dini estimate from advective form, preserving actual full projection, is
E₀′≤(σ′+V₀+E₀)E₁−νΣ |k|₂²e^{σr}||e_k||₂+V₁ E₀+||r_v||_σ.
Choose σ′≤−(V₀+δ) and positive σ on the slab, then for E₀≤δ:
E_b≤e^{∫ V₁}(E_a+∫||r_v||_σ).
This may give a larger initial step than viscosity-only smoothing, but consumes analytic radius. Re-enlargement or a new radius requires proof, not a reset. Finite Galerkin version gives the same existence justification.

For time polynomial v(t)=Σ_{j=0}^p a_j(t−a)^j, full residual coefficients
r_l=(l+1)a_{l+1}+Σ_{i+j=l} B(a_i,a_j)−νΔa_l
with absent coefficients zero. Then R_int≤Σ ||r_l||_w h^{l+1}/(l+1). Every quadratic output, not merely retained Galerkin k, must be included; interval FFT may be used only with a rigorous whole-output error bound. Actual dense continuous-time RK interpolant can also be audited this way; snapshot-to-snapshot interpolation without its full residual is not a certificate. On switching centers add the verified weighted norm of v_old(b)−v_new(b) to inherited E_b, and use nonincreasing weights or a verified radius-conversion bound. No resetting uncertainty because numerical trajectories agree. This method charges no physical dissipation allocation.

## 3. Exact first carry from the RIGHT initial datum

The prior degree8 structural certificate to .0335 used the DIFFERENT shape((0,−1,1,−1),1) and ν=1/46750, as shown in event_exact_center_high_order.py at d12464cae27392ee71acf31fcc73dd0d9cbf43b0. It is not an inherited enclosure for the raw pressure event of abc=(−1,−1,−1,−1), hel=−1, ν=1/1000 (native run code at 21ef6671277683916342ad19b15654fe77f19b52). Its initial rational velocity is reconstructed independently exactly; initial H=7781/16000, endpoint U=1,V=2, matching native expectations. Exact degree-1 Taylor center v=a₀+t a₁ with a₁ full NS derivative; residual constant zero, r=t r₁+t²r₂. Mode counts a₀=20,a₁=92,r₁=308,r₂=572 (all generated outputs). Companion exact rational complex Fourier audit computes all coefficients and moment upper bounds at σ₀=.1, exp via finite rational series and positive geometric tail.

With δ=10⁻⁶, h=1/32000, validated V₀≤16.8930813898, V₁≤32.0669002658; residual coefficients norms R₁≤324.387529061, R₂≤255.721718836. Set σ(t)=.1−(V₀+δ)t. Exact rational Gronwall with e^x≤1/(1−x) for 0≤x<1 gives inherited velocity error bound at h:
||u(h)−v(h)||_{σ(h)}≤1.585538349×10⁻⁷ <δ/2, σ(h)≥.0994720911753.
All quantities in these inequalities are exact rational, the decimals are rounded outward summaries. Initial velocity error is zero by matching exact initial datum. For each actual material endpoint use approximate linear path X̃(t)=X_exact(0)+u₀(X_exact(0))t; initial error zero for this *mathematical* center, not an assertion of zero discrepancy for stored dyadic particle coordinates. Its residual ≤t[A₁,0+2A₀,1], since initial speeds ≤2 and pointwise derivative moments bound spatial displacement. Gronwall with same V₁ and δ bounds both position errors by 5.417819084×10⁻⁸ at h. This is a genuine rigorous initial carry of the original periodic problem. The explicit checked radius/velocity/particle guards prevent circular continuation on this initial strip only. The interval gap to .58 remains unbridged; it must not be joined to the numerical .5615 checkpoint by fiat.

## 4. Explicit full pressure, position and curvature bound

Let actual unweighted vector moments M_j=Σ|k|₁^j||û||₂, j≤5, and use norm upper bounds for them. A vector derivative of any order j has pointwise multilinear operator norm bounded by M_j (each Fourier factor |k|₂^j≤|k|₁^j). For nonnegative sequences define convolution majorants
C_j(A,B;l)=Σ_{i=0}^j binom(j,i) A_i B_{j−i+l}.
From complete NS jets and Poisson Riesz multipliers:
N_j=M_j(u_t)≤ν M_{j+2}+C_j(M,M;1),
T_j=M_j(u_{tt})≤ν N_{j+2}+C_j(N,M;1)+C_j(M,N;1),
P_j=M_j(p)≤C_j(M,M;0), P_{t,j}≤2 C_j(N,M;0),
P_{tt,j}≤2 C_j(T,M;0)+2 C_j(N,N;0).
These follow coefficientwise by full convolution and Euclidean contraction; all frequency pairs included. Need N through j=3, T through j=1, P through j=3, P_t through j=2 and P_tt through j=1: M_j through j=5 suffice.

For a validated center with moment maxima V_j^0 and error radius δ at weight σ,m, actual M_j≤V_j^0+δ if j≤m, or V_j^0+δ (j−m)!/σ^{j−m} if j>m and σ>0. This latter follows from e^x≥x^l/l!. It is coarse but explicit. Let U_*=M₀, a=P₁+νM₂, a_p′=P_{t,1}+P₂U_*, a_p″=P_{tt,1}+2P_{t,2}U_*+P₃U_*²+P₂a,
a′=a_p′+ν(N₂+U_*M₃).
These bound endpoint velocities, total material acceleration, first and second material derivatives of pressure acceleration, and derivative of total acceleration. Use actual pair separation lower bound ρ_*>0. For d=U−V and L=¼I+3nnᵀ:
d_0=2U_*, d_1=2a, d_2=2a′,
n_1=d_0/ρ_*, n_2=(4a+3 d_0²/ρ_*)/ρ_*,
L_0=13/4,L_1=6 n_1,L_2=6(n_2+n_1²).
Indeed n′=(d−qn)/ρ, n″=(F−q′n−2qn′)/ρ with actual F=a_X−a_Y and |q′|≤|n′||d|+|F|.

For h(u)=m(|u|)u, m(s)=s²/(s+W), W>0, the explicit derivative bounds on such endpoint balls are |h|≤U_*², ||Dh||≤2U_*, ||D²h||≤4, ||D³h||≤18/W. The second follows from m≤s, |m′|≤1; D²h formula in prior audit has norm ≤3|m′|+s|m″|≤3+8/27<4. For D³h, m scalar radial Hessian has operator bound ≤max(m″,m′/s)≤2/W. D³(m u) consists of three D²m times direction vectors plus uD³m. Multiplying radial D³m by s gives bound s|m'''|+3|m″−m′/s|≤6/W+6/W. Sum with 6/W from first three terms gives 18/W. At zero use the continuous derivatives through third order (leading h=W^-1|u|²u). No uniform velocity assumption outside a locally validated ball.

Let H₁=2U_*, H₂=4,H₃=18/W. With e=h(U)−h(V), F_p=a_X^p−a_Y^p, A_p=Dh(U)a_X^p−Dh(V)a_Y^p, use
e_0=2U_*²,e_1=2H₁a,e_2=2(H₂ a²+H₁a′),
F_{p,0}=2P₁,F_{p,1}=2a_p′,F_{p,2}=2a_p″,
A_{p,0}=2H₁P₁,
A_{p,1}=2(H₂aP₁+H₁a_p′),
A_{p,2}=2(H₃a²P₁+H₂a′P₁+2H₂a a_p′+H₁a_p″).
For the exact signed raw pressure f=A_p·Ld+e·LF_p, define
C₂(X,Y,Z)=X₂Y₀Z₀+X₀Y₂Z₀+X₀Y₀Z₂+2(X₁Y₁Z₀+X₁Y₀Z₁+X₀Y₁Z₁).
The full |f″|≤C₂(A_p,L,d)+C₂(e,L,F_p). Analogous first derivative and value bounds are the complete triple-product rules. This is a computable sufficient majorant, not necessarily useful: it does not exploit numerical actual signed interval correlations. To tighten it one must interval-enclose the actual signed jets and combine them before taking extrema (including the axial pressure factorization where symmetry is certified). No claim that this loose upper bound equals the true curvature.

Particle center x̃(t) with residual r_X=x̃′−v(t,x̃) inherits its initial error η_X(a); on a slab η_X(b)≤exp(h V₁^0)[η_X(a)+∫_a^b(M₀(e(t))+||r_X||)dt]. Same Y. If the true and approximate separations both have lower bound ρ_*, ||n−ñ||≤2(η_X+η_Y)/ρ_*, ||L−L̃||≤6||n−ñ||.
Pointwise pressure gradient difference at the same point obeys
||∇p(u)−∇p(v)||∞≤C₁(M(e),M(u)+M(v);0);
the pressure acceleration comparison at actual vs approximate endpoint adds P₂(v)η_X and any separately measured pressure-evaluation rounding/projection discrepancy. Velocity at endpoint error ≤M₀(e)+M₁(v)η_X. Thus let E_d,E_e,E_F,E_A,E_L bound differences of the corresponding five factors. Telescoping the product exactly before bounding gives
|f−f̃|≤E_A L₀ d₀+A_{p,0}E_L d₀+A_{p,0}L₀E_d+E_e L₀ F_{p,0}+e₀ E_L F_{p,0}+e₀ L₀ E_F.
For the diagnostic f̃ to be validated, evaluate the exact finite pressure coefficients from v (all full quadratic output) and interval sin/cos at the approximate pair, or rigorously enclose FFT/phase evaluation. Floating padded diagnostic f̃ values alone are insufficient.

If E controls both M₀(e) and M₁(e), e.g. m≥5, and η=η_X+η_Y, an illustrative exact coarse sufficient budget at local M₀≤38,M₁≤236,M₂≤2870,ρ_*≥.4 is
|f−f̃|≤101800556 E+26966451632 η
(+ verified evaluation error).
Here both true and approximate moments fit the bounds; E_d≤2E+236η, E_F≤2·549E+P₂(v)η, E_A≤76 E_F+4P₁ E_d, E_e≤76E_d and E_L≤30η; substitution into the product formula gives those exact integers (P₁=2·38·236, P₂=2·38·2870+2·236²). For target .001 alone this particular coarse sufficient condition permits E<9.8232×10⁻¹² if η=0, or η<3.7084×10⁻¹⁴ if E=0. These are **not necessary** tolerances; actual signed local factors and exact axial formula can tighten drastically. Pointwise bounds here are local conditional, no global boundedness or D₃ spending.

## 5. Actual native coefficient audit, and quantitative LIMIT not a restart

Action 51841372671 job 160272711602 fetched the actual SHA-identified native N192 artifact from 51829975199. Companion script treats IEEE-754 binary64 values as exact dyadic stored coefficients. Every real/imag component is scaled by 2⁴⁴ exactly, rounded upward by ceil, and accumulated in integer |k|₁ bins (individual value bound, safe int64 chunk sum and no Nyquist nonzero independently guarded). The weighted vector Euclidean norm is bounded by these exact component absolute upper sums; exact real symmetrization and orthogonal Leray projection can only lower the weighted norm. Thus this gives actual coefficient-moment upper bounds for the exact projected polynomial represented by the native checkpoint. It gives NO error of this polynomial to the true NS history. No FFT used in this audit, no assumption that tail mass bounds missing modes. Full exact integer shell sums and rational moment bounds archived in the workflow artifact.

Four native snapshots were supplied: .5615, .6, .65, .66825, not full .58 and .59 coefficient snapshots or continuous intervening RK stages. At .5615, M₀..M₅ upper decimals rounded outward:
[34.86880,197.60540,2061.82899,36433.72086,926034.44806,29576382.20021].
At .6 these are approximately [37.41340,235.83153,2869.98507,60396.05722,1830350.74750,69644232.42327]. These are rigorous upper bounds of the checkpoint polynomial via their stored exact fractions; not actual moment values of the continuum u.

For diagnosis of the majorant only (no physical restart was executed), consider the hypothetical distinct IVP whose exact initial datum would be the checkpoint polynomial and exact stored pair. For a constant center v(t)=v₀, ||r_v||_w≤ν V₂+V₀V₁ as above; at σ=.001,m=0, target local velocity radius δ=10⁻⁸, the .5615 actual moments give residual upper ≈7004.56189 and conservative safe slab h≈3.5691×10⁻¹³. Within this hypothetical slab only, pair separation ≥half its starting lower bound, and the complete curvature majorant is ≈2.77217×10¹⁶ (about 9.33×10¹³ times user target 297). At .6 residual bound ≈8991.35342, h≈2.78045×10⁻¹³, curvature majorant ≈6.17981×10¹⁶. Exact numerical details for m=0 and m=5, and all four inputs, are in the audit. The m=5 norm carries derivative uncertainty without shrinking radius but is much larger and even less efficient for this constant center. **No claim that actual curvature exceeds 297 follows from this huge upper bound.** The majorant is too coarse, and there is no inherited continuum error E_a/η_a from the original t=0 to these snapshots. We therefore cannot apply even the hypothetical slab to the real trajectory. Nor can we claim it covers [.58,.59] or provides a pressure diagnostic ε=.001. This is a quantitative obstruction of the current validation method, not physical absence of a preturn.

## 6. Required next validation without reset

The real path requires certified continuous time-polynomial/residual reconstruction from the original exact datum through all accepted steps, full projected convolution including discarded high output and verified FFT/roundoff bounds. It may be re-executed as a *numerical approximation* to the same original history with all residual certificates stored; its errors must propagate from the exact initial field and exact initial pair positions, and survive changes of center/resolution. Use local signed pressure/velocity/particle jet intervals and the actual axial factorization for tight event signs and curvature, not a global absolute moment majorant if the latter fails. If rigorous sign bounds at denser times straddle a strict four-decimal bin, a curvature bound can be replaced by direct validated sign endpoints plus transversality; either still requires the continuous original history error. A positive/negative sample on three convergent grids and dt/2 remains numerical until these errors are certified. The requested |f″|≤297 and ε≤.001 on the actual [.58,.59] path are NOT achieved here. No global proof is claimed.

## 7. Additional true same-datum H¹ certificate, independent of analytic pointwise tube

Apply the separately derived signed H¹ stability theorem at 9788965d1911672fa81b03dd9ec5d22ab3df94e7, with the **same degree-1 full center constructed from exact original axial t=0**, no center jumps or resets. The exact all-mode Fourier squared residual norms provide outward ceilings:
||r₁||₂≤12.489242437, ||∇r₁||₂≤27.046438337,
||r₂||₂≤7.174239494, ||∇r₂||₂≤20.879349173.
These are obtained by exact rational Parseval sums and integer-square-root outward ceilings to 10⁻⁹. Full coefficient ℓ¹ moments bound α(t)≤26+(15959/150)t and B(t)≤54+(260617/750)t. Both E=||u−v||₂ and X=||∇(u−v)||₂ start at zero at exact t=0. On each slab ending b=a+h, h=10⁻⁶, integrate the upper polynomial residual exactly:
I_j=||∇^j r₁||₂(b²−a²)/2 + ||∇^j r₂||₂(b³−a³)/3.
Apply carried recurrence E_new=(E_old+I₀)/(1−α_i h), X_new=(X_old+B_i h E_new+I₁)/(1−2α_i h) using e^x≤1/(1−x) and outward ceiling 10⁻¹⁵ at every slab. Integrated residual version follows directly from the same signed differential inequality; envelope values at b bound the entire slab. Bootstrap condition X_new<ν/16=1/16000=.0000625 checked at every step.

**2091 consecutive accepted exact rational slabs** give t=.002091 with E≤139153113/5000000000000=.0000278306226 and X≤62494560917/10¹⁵=.000062494560917. Next slab at t=.002092 would give X_bar=.000062556025194>ν/16 and is rejected (not a physical event). This is a true original-solution H¹ continuation proof about 67 times farther than the separately certified analytic pointwise-error strip, and an independently useful step in historical stability. It does NOT transfer H¹ into pointwise pressure or pair position error in 3D without an additional verified high-regularity tube/parabolic smoothing argument. Thus the raw-pressure decimal certificate still requires the missing history to .58–.59 and appropriate stronger norm/observable enclosures.
