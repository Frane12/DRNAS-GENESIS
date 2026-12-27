# CORE: actual positive transverse F2 regeneration with arbitrarily small entropy/energy price across finite same-history families

**DOKAZANO, scoped.** A genuine globally smooth axisymmetric-no-swirl R³ seed has strictly positive transverse second-curvature regeneration driven by actual deformation, simultaneous with positive enstrophy growth and χ>1. Its genuine scaled finite-energy histories have large positive raw F2 regeneration despite short natural lifetime and small actual convex entropy budget. For every finite number of alternating increase/decrease windows one can realize them on a single actual full 3D finite-time trajectory (different initial data for different finite counts). Thus finite entropy+lifetime alone cannot imply a uniform unweighted *positive raw geometry regeneration* bound across all such fields. This is not a counterexample to a data-dependent cumulative bound, not a singularity, and not an infinite one-fixed-datum construction or a sign claim for the full centered J′/I_b.

## 1. Exact full Cartesian transverse Hessian for axisymmetric-no-swirl

Let u=u_r(r,z)e_r+u_z(r,z)e_z be a smooth axisymmetric no-swirl R³ field, ω=ωθ eθ, η=ωθ/r. Cartesian coordinates x,y,z and fixed planar 90-degree rotation J with J(x,y,0)=(-y,x,0) give ω=η J x_perp. Thus for any ordered i,j=1,2,3,
`∂ijω = η_ij Jx_perp + η_i J e_j^perp + η_j J e_i^perp.`
At r>0, nonzero ω direction is ±eθ, so projection onto plane perpendicular to ω removes first term and radial projection of J e_i^perp equals −(eθ)_i. There is no e_z component. The exact projected vector is
`P_⊥∂ijω=−e_r[(eθ)_j η_i+(eθ)_i η_j].`
Axisymmetry gives eθ·∇η=0, |eθ|=1. Summing **all ordered Hessian indices** (includes angular derivatives via Cartesian formula and cross multiplicities) yields
`F_2^0=Σ|P_⊥∂ijω|²=2|∇η|².`
This is true transverse second curvature, not full Hessian or scalar amplitude curvature. At axis r=0 and ω nodal set use a.e. identity; η smooth for regular no-swirl fields. At η=0 on a positive-measure set, ∇η=0 a.e. by Sobolev locality. Similar locality gives ω derivatives through order2 zero a.e. on its positive-measure zero set. Thus integral identity exact. Regularized a_*>0 store (F_2^{a_*}=Σ[|∂ijω|²−(ω·∂ijω)²/(R+a_*)]) is ≥true transverse; as a_*↓0 it converges to this true integral by dominated convergence at any fixed smooth time with ||∇²ω||₂ finite. No assumption of no vorticity zeros.

The actual no-swirl NS vorticity equation for η is
`D_tη=ν(Δη+2η_r/r)`
in full R³ cylindrical symmetry, where Δη includes usual 1/r radial term. Inviscid η is transported, but ∇η is deformed. Actual derivative:
`d/dt ||∇η||²=−2∫∇η·S∇η+2ν∫∇η·∇(Δη+2η_r/r).`
The first term is genuine spatial deformation growth, no forcing or prescribed singular shape. At smooth Gaussian initial datum all terms finite.

## 2. Explicit rational Gaussian positive-regeneration seed

Use prior Gaussian ψ=r² z exp[−(r²+z²)/2],
`v_r=−r(1−z²)e^(−|x|²/2),quad v_z=(2−r²)z e^(−|x|²/2),quad η_v=−z(r²+z²−7)e^(−|x|²/2).`
Smooth compact-decaying Cartesian polynomial Gaussian, divergence-free, no swirl, η in L²∩L∞. From previous exact check,
`P[v]=−(64π/81)√(2π/3)<0.`
Independent exact cubic computation of ∫∇η_v·S_v∇η_v: with s=r², t=z², after extracting cubic Gaussian e^(-3|x|²/2), polynomial integrand is
`98−378t+508t²−268t³+42t⁴−2t⁵
+s(−77+267t−301t²+85t³−6t⁴)
+s²(16−34t+44t²−6t³)
+s³(−1+t−2t²).`
Compute directly using
`η_r,η_z, S_rr=∂r v_r, S_zz=∂z v_z, 2S_rz=∂z v_r+∂r v_z`
and `∇η·S∇η=η_r² S_rr+η_z² S_zz+η_rη_z(2S_rz)`. Moments under normalized cubic Gaussian measure: E[s^i]=i!(2/3)^i, E[t^j]=(2j−1)!!/3^j. Rational sum=4464/243=496/27. Thus
`∫∇η_v·S_v∇η_v=(496/27)(2π/3)^(3/2).`
Reverse sign u0=−B v for B>0; η reverses and S reverses, so cubic deformation contribution to d||∇η||² is `+(992/27) B³ (2π/3)^(3/2)`. Viscous term is finite fixed coefficient times νB². For sufficiently large fixed B, actual derivative is strictly positive initially, and so is true F2^0 derivative (twice that expression). Also P positive cubic and Y=P−νA>0, χ=UY/(ν Z²)>1 for large B. Therefore by smooth continuity on one actual seed solution there is fixed short interval [a,b], 0<a<b, on which true F2^0 derivative and Z′ strictly positive, χ>1 with margins.

This seed is globally smooth NS by the classical axisymmetric no-swirl theorem, with η0∈L²∩L∞ and finite energy/smooth data (Ukhovskii–Yudovich 1968, DOI 10.1016/0021-8928(68)90147-0). This is only seed global existence; no arbitrary-data global theorem used. For a fixed physical regularizer a_*>0, one can also obtain actual positive regularized F2 endpoint growth by taking sufficiently large B and fast time, or by the exact scaled family below. No need infer sign of instantaneous derivative by differentiating a singular a_*=0 limit.

## 3. Exact scaled genuine positive refill and small physical cost

For seed u(t), define exact fixed-ν NS scaling u_λ=λu(λx,λ²t). Then ω scales λ², ∇²ω λ⁴, volume λ^-3, so raw regularized F2 evolves
`∫F2^{a_*}(u_λ(t))=λ^5 ∫F2^{a_*/λ^4}(u(λ²t)).`
By §1, for endpoints a,b fixed, effective a_*/λ⁴→0 and true difference d=∫F2^0(u(b))−∫F2^0(u(a))>0. Hence actual scaled positive raw-regeneration increment ≥(d/2)λ^5 for sufficiently large λ. On the whole scaled growth interval [a/λ²,b/λ²], raw store≥λ^5 true F2^0(u(λ²t)), whose positive minimum gives integrated raw F2≥c λ³, while χ invariant, Z′>0 by exact scaling. These are genuine positive changes, not merely large decaying initial curvature.

Initial actual convex entropy cost `∫Φ_{a_*}(ω_λ(0))≤∫|ω_λ(0)|=λ^-1 ||ω0||₁` (Gaussian finite L¹). Initial energy U_λ=λ^-1U0, energy clock ∫Z≤U_λ/(2ν)=O(λ^-1); hence actual full weighted orientation entropy price also O(λ^-1). Natural physical duration λ^-2 shrinks but raw curvature birth/refill increases faster. This disproves any uniform raw positive F2 variation or raw time integral bound based solely on a common finite actual initial entropy and kinetic energy upper bound across admissible fields. It does NOT disprove a bound depending on initial Z0 or higher data norms (those scale differently), or any weighted or signed centered full remainder estimate.

## 4. Uniform decay of this particular known global seed permits a later decline window

No assumption of general NS decay through singular time. For this globally smooth special seed, ∫Z finite gives arbitrarily small Z at some late time. GN gives ||u||3≤C U^.25 Z^.25 then small enough for ordinary derivative estimates at orders 1,2,3. At order h, nonlinear derivative `||∇^{h−1}N||₂≤C_h ||u||3||∇^{h+1}u||₂` for h=1,2,3 by Leibniz/Sobolev/GN. For h=3, products ∇u∇²u controlled by L⁴ each; GN exponents for interpolation between u L³ and ∇⁴u L² are 5/14 and 9/14 (sum1). Term u∇³u controlled L³×L⁶. For h=2 use ||∇u||₄²≤C||u||3||∇³u||₂, and h=1 uses ||u||3||∇u||6. With small L³ all three energy inequalities give
`Z′≤−ν A, A′≤−ν B3, B3′≤−ν ||∇⁴u||²,quad B3=||∇³u||²=||∇²ω||².`
Smallness persists since U,Z decrease, so bootstrap not circular. Monotonicity and ∫Z finite yield Z=O(t^-1). Integrate Z′ inequality from t/2 to t to get A=O(t^-2), then A′ similarly B3=O(t^-3). Also |Z′|≤C A=O(t^-2). True F2^0≤B3→0, whereas positive on growth interval, so choose fixed later [c,d_t] with b<c<d_t and true F2^0(d_t)−F2^0(c) strictly negative. No monotone assumption outside this one eventual small-data seed. Finite smooth prefix supplies global bounds Z(t)≤C/(1+t), |Z′|≤C/(1+t)², B3≤C/(1+t)³ for this particular seed.

## 5. Arbitrarily many finite genuine up/down windows on ONE full NS solution

Fix finite N. Let λ_j=Λ D^j, j=0,...,N−1 with D²>d_t/a and later sufficiently large for strict dominance estimates. Consider exact global translated scaled **seed** trajectories u_j(x,t)=λ_j u(λ_j(x−x_j),λ_j²t). Their growth windows J_j=[a/λ_j²,b/λ_j²] disjoint. Decline windows [c/λ_j²,d_t/λ_j²] for j≥1 lie between J_j and J_{j−1}. For sufficiently large common Λ, effective regularizer a_*/λ_j^4 small enough for strict positive and negative raw F2 endpoint changes of magnitude at least c0 λ_j⁵ on own seed. Other packets' raw regularized F2 at any t in these windows bounded by full B3:
- i>j: λ_i⁵ C/(λ_i² t)^3 ≤C λ_j⁵ D^{−(i−j)} /a³.
- i<j: ≤C λ_i⁵=C λ_j⁵ D^{−5(j−i)}.
Thus choosing D large makes sum of all other raw endpoint sizes smaller than c0 λ_j⁵/4, uniformly finite N. Similar Z and derivative estimates from §4 and earlier multi-packet argument give on J_j total independent-sum Z and Z′ dominated by j, strict total Y>0 and χ>1 (positive seed χ margin, U_sum≥U_j). This step alone is still only independent scalar sum; next step proves actual full NS.

For fixed finite N,Λ,D,T=d_t/Λ², all exact seed trajectories have finite common high Sobolev norms on [0,T] because seed globally smooth. Form approximate translated sum V=Σu_j, with actual NS projected residual `r_V=P_Leray Σ_{i≠j}(u_i·∇u_j)`. As all distances |x_i−x_j|→∞, ||r_V||_{L∞H^{m−1}}→0 for any needed integer m≥4: each continuous finite-time trajectory image compact in H^m, approximate uniformly by finitely many compactly supported smooth profiles; translated compact products zero at large separation, product norm control and bounded Leray in Sobolev. This is not an assumption of disjoint evolved support; tails overlap but residual tends to zero by translation. The actual unforced solution v starts at V(0); projected H^m error equation with e=v−V has standard energy inequality
`d||e||H^m²/dt+ν||∇e||H^m²≤C(ν,M_m)||e||H^m²+Cν||r_V||H^{m−1}²`
on bootstrap ||e||H^m≤1, from Sobolev product estimates, bounded approximate norms and viscosity. Uniform error→0 by Gronwall with e(0)=0, and strong continuation yields actual solution throughout fixed T. No global existence asserted for the glued arbitrary field. Pressure is the true full Poisson pressure; cross nonlinear pressure is included by projected residual and error, not assumed zero. Actual pressure Hess differences controlled in Sobolev by actual gradient trace source and bounded Riesz multipliers, where needed. Constants may grow with N,λ_j,T but separation chosen afterwards for each finite collection.

Full regularized F2 is a continuous functional of u in H^m for m sufficiently large (A_{a_*}(ω) bounded Lipschitz, ∇²ω L², ω L∞). Independent-sum F2 of translated profiles converges uniformly in time to sum of own F2: approximate each compact trajectory image by compactly supported profiles in H^m; for widely separated compact profiles the local nonlinear functional adds exactly (on each support full ω equals that profile), then continuity controls tails. Thus actual glued v inherits strict positive and negative endpoint differences proved above, and all lower observables Y,χ on growth windows. In fact F2 itself ≥cλ_j⁵ uniformly on J_j, from seed true positive minimum, nonnegative other stores and arbitrarily small errors. So this is a genuine single full NS trajectory per finite N with multiple raw F2 up/down/up windows, strictly increasing enstrophy on the growth windows. It is not necessarily a sequence of running Z records—earliest largest scaled packet can dominate past record—nor a projected high-band centered source sign theorem.

Total initial energy of actual datum ≤(Σλ_j^-1/2√U0)^2=O(Λ^-1) uniformly finite N. Full initial convex entropy ≤||ω(0)||1≤Σλ_j^-1||ω0||1=O(Λ^-1). Exact actual energy identity bounds ∫Z≤U(0)/(2ν). Thus actual entropy dissipation budget also O(Λ^-1), while summed genuine positive raw F2 regeneration over chosen disjoint growth windows ≥cΣλ_j⁵ and actual raw ∫F2 over these intervals ≥cΣλ_j³. This is not merely splitting one monotonically decaying packet: decline intervals are actual strict decreases between the selected increases, with temporal scale compatibility and full pressure proven. No independent resets. A fixed desired total energy can optionally be supplied by a broad non-growing distant smooth no-swirl reservoir with negligible Z/entropy and derivative contributions as in earlier fixed-energy gluing, but not necessary for the uniform upper-budget obstruction (and not invoked in the proof).

## 6. Honest scope and connection to unweighting

This construction shows why finite kinetic/convex-entropy cost plus short natural lifetime cannot by themselves give a uniform unweighted first-data-independent **positive** F2 regeneration or raw time-integral bound. Local genuine deformation feeds transverse curvature and scale factors amplify it more strongly than entropy and lifetime cost. The previous all-dyadic weighted mixed TV theorem is not contradicted; its explicit K,M weights matter. The construction varies initial fields with Λ,N and has divergent high initial norms across that family; it cannot be passed to infinitely many increasing scales while retaining one smooth initial datum by the estimates here. Nor does raw F2 positive change determine the original centered J′/V_h/I_b signed source, which contains actual W migration, orientation projection, pressure and other couplings. It is an adversarial test of unweighted geometry absorption, not a counterexample to full signed critical remainder closure.

Global regularity and unlimited regeneration of ONE fixed smooth datum remain OPEN. No new J_E/A or ¾D3 budget used.
