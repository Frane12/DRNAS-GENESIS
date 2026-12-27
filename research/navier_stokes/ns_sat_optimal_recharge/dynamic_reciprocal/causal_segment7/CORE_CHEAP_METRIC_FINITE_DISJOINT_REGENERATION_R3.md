# CORE: actual cheap material deformation and arbitrarily many finite disjoint growth windows

**DOKAZANO, scoped.** Full unforced 3D NS on R³, ν>0. A nontrivial dimensionless material-metric episode with positive enstrophy growth and χ>1 has no uniform positive minimum unweighted physical energy cost. Stronger: for every finite N, fixed U*>0 and arbitrarily small ε>0, there is a smooth finite-energy initial datum with U(0)=U* whose single genuine NS trajectory has N temporally disjoint intervals of strict total Z′>0 and χ>1 and nontrivial material deformation on corresponding regions, while ν∫Z dt<ε over the whole selected horizon. These are not necessarily growing *running global records*. The initial data and their high norms and time horizon vary with N and ε. Nothing here proves infinite regeneration, a singular solution, or impossibility of a data-dependent cumulative estimate.

## 1. Exact full-NS scaling

Write U=||u||², Z=||ω||², A=||∇ω||², P=<ω,Sω>, Y=P−νA=Z′/2, χ=UY/(ν Z²). Exact NS scaling u_λ(x,t)=λu(λx,λ²t), p_λ=λ²p(λx,λ²t) at the same ν gives Uλ=λ^-1 U, Zλ=λ Z, Aλ=λ³ A, Pλ,Yλ=λ³(P,Y), χλ=χ. The Lagrangian flow Xλ(a,t)=λ^-1X(λa,λ²t), derivative Fλ(a,t)=F(λa,λ²t). Relative metric Mλ(a;t1,t2) formed from Fλ(t2)Fλ(t1)^−1 is identical to scaled base relative metric. Every dimensionless finite material deformation episode is preserved and its underlying spatial volume scales λ^-3, but duration scales λ^-2 and ν∫Zλ dt=λ^-1ν∫Z dt. The exact energy identity remains U′=−2νZ.

## 2. Explicit globally smooth genuine seed with positive local growth

Use cylindrical r,z and streamfunction ψ=r² z exp[−(r²+z²)/2]. The field v_r=−(1/r)ψ_z=−r(1−z²)e^(−|x|²/2), v_z=(1/r)ψ_r=(2−r²)z e^(−|x|²/2), v_θ=0. At r=0 this is a smooth Cartesian polynomial Gaussian, and div v=(1/r)∂r(rv_r)+∂zv_z=0 exactly. Vorticity ωθ=∂zv_r−∂rv_z=−rz(r²+z²−7)e^(−|x|²/2), hence ω/r ∈ L²∩L∞ as well as all needed smooth Sobolev classes. Here q=Sω=(v_r/r)ω exactly, not a reduced independent dynamical ansatz.

Gaussian integration gives
`U= (7/4)π^(3/2), Z=(63/8)π^(3/2), A=(693/16)π^(3/2).`
For U,Z,A the normalizing measure factors into s=r² exponential mean 1 and t=z² with E[t^n]=(2n−1)!!/2^n. The A integrand after Gaussian removal is
`t[(1−s)(s+t−7)+2s]²+s[(1−t)(s+t−7)+2t]²+t(s+t−7)²`,
whose contributions are 107/8, 297/16, 91/8. This includes the angular derivative of the vorticity vector; it is not a two-dimensional model.

For P the cubic Gaussian integral is
`P[v]=−2π∫r³e^(−3r²/2) dr ∫(1−z²)z²(r²+z²−7)²e^(−3z²/2) dz
=−(64π/81)√(2π/3).`
Indeed radial factor 2/9 with E[r²]=4/3, and normal z variance 1/3 gives E[(1−z²)z²]=0, E[(1−z²)z⁴]=−2/9, E[(1−z²)z⁶]=−20/27, total 16/9.

Set seed u0=−Bv for B sufficiently large at given ν. U,Z,A multiply B² and P changes sign and multiplies B³, so Y>0 and χ>1 (indeed χ as large as desired). Fix a compact subinterval [a,b] strictly inside a positive-time interval of strict Y>0 and χ>1; choose a>0. The strain is nonzero somewhere initially (P≠0); by smooth continuity there is a compact material region and short [a,b] with strictly nontrivial relative metric M(a,b)−I. Shrink the common interval if necessary, with fixed positive margins.

The seed has global smooth solution by the classical axisymmetric no-swirl theorem; its conditions hold since the Gaussian has finite energy, smooth derivatives and ω0/r in L²∩L∞. Primary reference: M. R. Ukhovskii and V. I. Yudovich, *Axially symmetric flows of ideal and viscous fluids filling the whole space*, PMM 32 (1968), 59–69, English translation J. Appl. Math. Mech. 32, 52–61, DOI 10.1016/0021-8928(68)90147-0, https://www.sciencedirect.com/science/article/abs/pii/0021892868901470. This theorem concerns the special seed only, not the perturbed multi-packet full solution.

## 3. Large-time seed estimates without assumptions about singular general data

For this known smooth global seed, U bounded and ∫_0^∞Z dt≤U0/(2ν). Hence at some finite t0, Z is small enough that ||u||3≤C U^(1/4) Z^(1/4) is below the smallness constants in the following ordinary higher energy estimates. The H¹ nonlinear term is bounded by C||u||3 A, using Sobolev ||∇u||6≤C||Lu||2. Thus once small, Z′≤−νA and stays decreasing, because U also decreases. The H² energy estimate uses ||∇u||4²≤C||u||3||∇³u||2 (GN interpolation) and ||∇²u||6≤C||∇³u||2 to bound |<∇N,∇Lu>|≤C||u||3 ||∇³u||2². With threshold chosen sufficiently small, A′≤−ν||∇³u||2² and A is nonincreasing thereafter. Since ∫Z finite, monotonicity on [t0,∞) implies Z(t)=O(t^-1). Integrating Z′≤−νA from t/2 to t and using monotonic A gives A(t)=O(t^-2). The absolute H¹ balance then gives |Z′|≤C A=O(t^-2). Smoothness on initial finite interval supplies finite bounds there. Therefore constants C0,C1 with
`Z(t)≤C0/(1+t), |Z′(t)|≤C1/(1+t)^2, t≥0`
are available for the one specific seed. No circular use of global general regularity.

## 4. Arbitrarily many rigorously temporally compatible disjoint windows

Fix finite N. Let λ_j=ΛD^j (j=0,...,N−1), D>b/a, and form exact translated seed trajectories u_j(x,t)=λ_j u(λ_j(x−x_j),λ_j²t) for all t≥0. Their selected windows J_j=[a/λ_j²,b/λ_j²] are disjoint. First consider the formal sum of independent scalar energies. On J_j, scalar seed growth contribution λ_j³ Z′(λ_j²t) has lower bound d λ_j³ for fixed d>0. For i>j, decay gives
`λ_i³ |Z′(λ_i²t)|≤ C1 a^-2 λ_j³ D^{−(i−j)}`;
for i<j, it gives ≤C1 λ_j³D^{−3(j−i)}. Thus the sum of all other |Z′| is at most O(D^-1)λ_j³, with constants independent of N. Likewise sum other Z is O(D^-1)λ_j, using decay for i>j and boundedness for i<j. Choose D sufficiently large that total Z′>0 and χ_total>1 with strict margins in each J_j. Namely U_total≥U_j, Y_total=Z′_total/2, and Z_total=Z_j[1+O(D^-1)] while Y_total≥Y_j[1−O(D^-1)], where base Z_j,Y_j have strictly positive minima after rescaling. This is merely the independent-sum scalar calculation until the next section proves actual dynamics.

Fix desired U*>0 and ε>0. Take common Λ sufficiently large that total seed packet initial energy Σλ_j^-1 U0<U*/2. Add one distant broad smooth axisymmetric-no-swirl reservoir with fixed positive energy near U*−Σλ_j^-1 U0, adjusted by one amplitude coefficient. It may be a spatially broadened fixed Gaussian profile with mass-preserving amplitude scaling. Any such fixed seed profile with amplitude in a compact interval has smooth common short-time bounds. Hence on finite selected horizon T=b/Λ² its scalar Z and |Z′| bounded independently of Λ, negligible relative λ_j and λ_j³ as Λ→∞, and the total U improves the χ lower bound. Adjust the reservoir amplitude by the positive root of exact quadratic initial energy of all fields (cross scalar products tend to zero when translated far apart, so a valid root exists close to the desired isolated amplitude). This ensures actual initial sum U=U* exactly. One could use exact overall NS scaling to normalize U in a finite family, but that would not preserve the *arbitrary cheapness at fixed U*; hence we use reservoir instead.

## 5. Full nonlinear NS compatibility, pressure and metric

For fixed N,Λ,D,T, all independent trajectories including reservoir have finite common sup H^m norms on [0,T] for every integer m used. Their translated sum W is not an exact solution, but has exact projected NS residual
`R_W = P_Leray Σ_{i≠j}(u_i·∇)u_j`.
As all mutual separations tend to infinity, ||R_W||_{L∞([0,T];H^{m−1})}→0. Proof: each trajectory is continuous [0,T]→H^m, compact image; approximating compact image uniformly by finite compactly supported smooth approximants makes all products exactly zero at sufficiently large separation. Product H^m×H^{m−1}→H^{m−1} continuous for integer m≥4, Leray bounded in H^{m−1}. The same uniform approximation proves cross terms in U,Z, P, A and other finite derivative observables vanish. Reservoir amplitude adjustment stays in a compact small neighborhood of fixed nominal coefficient and smooth data dependence on the short horizon preserves uniformity.

Let actual unforced NS solution v start at W(0). For error e=v−W, divergence-free projected error equation has transport and deformation W·∇e+e·∇W, self e·∇e, and forcing −R_W. The standard H^m energy estimate, integrating by parts and absorbing H^{m−1} forcing against ν||∇e||_{H^m}² (with lower norm term for inhomogeneous H^m), yields on ||e||_{H^m}≤1:
`d||e||_{H^m}²/dt + ν||∇e||_{H^m}² ≤ C(ν,M_m)||e||_{H^m}² + Cν ||R_W||_{H^{m−1}}²`,
where M_m can use max sup||u_i||_{H^{m+1}} on this fixed horizon. With e(0)=0, Gronwall and bootstrap give sup||e||_{H^m}→0 as separation→∞; local strong continuation supplies actual existence to T because W and e are bounded there. No circular global existence claim for v. Constants can grow arbitrarily with N or Λ, but for each fixed finite case separation can be chosen afterwards. This is genuine full 3D coupled solution (centers not sharing symmetry). Pressure is its actual −Δp=tr((∇v)²); H^m control and bounded Fourier Riesz multipliers give corresponding pressure Hessian and gradient estimates in finite Sobolev norms, not prescribed pressure.

Strict whole-field Y>0, χ>1 on each J_j follow from the finite derivative-observable continuity and the independent-sum strict margins. Near each translated packet, other fields and derivatives are uniformly small on compact regions swept by its material flow, by translation and compact trajectory-continuity in Sobolev. Actual velocities and first derivatives there converge to packet velocities and gradients. ODE stability for X and its Jacobian F gives actual nontrivial relative metric change on packet region over J_j with a strict positive margin inherited from seed and its scaling. Translation and stability choose separation as large as needed for every finite collection of regions and windows. There are no independent resets; all windows are on the same actual unforced trajectory.

Finally, Σ∫_0^T Z_i dt≤Σλ_i^-1 U0/(2ν)=O(Λ^-1), plus bounded reservoir Z times T=O(Λ^-2). Uniform closeness of actual v to W makes the total integrated Z difference arbitrarily small by separation, so ν∫_0^T Z_v dt<ε with exact U(0)=U*. The energy dissipation is strictly physical, with no transfer or pressure counted as extra dissipation.

## 6. What is and is not ruled out

- **DOKAZANO:** no universal positive unweighted dissipative cost per fixed dimensionless nontrivial material deformation/growth episode using only U*,ν; not even arbitrarily many finite distinct simultaneous conditions force a large total unweighted cost.
- **DOKAZANO:** genuine full NS temporal compatibility of arbitrarily many finite temporally disjoint total Z′>0 and χ>1 windows, with actual spatially localized metric changes, in one solution per finite construction.
- **Not proved:** growing *global running record* status of later windows: the earliest high-scale packet can have established a larger previous Z. The first early positive interval can be a real global rising record by choosing the seed positive window beginning at t=0 and applying the same dominance estimate there, but later windows are labeled growth only.
- **Not proved:** infinitely many windows of one fixed smooth initial field; letting N grow, Λ→∞, or separation grow changes the datum, higher norms, and typically the time horizon. A finite-energy infinite superposition of increasingly high scales would generally violate uniform smooth-data Sobolev conditions, so we do not take that limit.
- **OPEN:** cumulative budget normalized by full NS scales/history, a data-dependent control, or an actual growing-record deficit. No conflict with global regularity. Neither the pressure nor the metric alone supplies the desired uniform contradiction from the energy clock. J_E/A and ¾D3 have not been used.
