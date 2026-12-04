# NS R3 UNIFIED-GATE01 — layered spectral absorption and switching energy clock

Inactive research successor of YOYO-LOG02 #218, exact head 69797050e40c91f47995b5fe446d164a4c89026f. References #153, #208, #213, #215, #216, #217, #219 and existing ADAPTIVE certificates. No new standalone workflow, native selection, scheduler, main or certificate changes. All PDE estimates are conditional on a sufficiently smooth, decaying, unforced incompressible R3 solution, fixed nu>0. Universal regularity UNKNOWN.

## 1. Layer distribution and operator bound

Use U=||u||_2^2, Y=||omega||_2^2, f=|omega|, xi=omega/f, V=(xi^T S xi-nu |grad xi|^2)_+ (zero at f=0). Exact magnitude energy and U'=-2nu Y give Y'/2 <= integral V f^2 -nu||grad f||_2^2. The curl formulation retains the actual nonlocal velocity/strain; pressure is not independently prescribed.

Let R(v)=(3 |{V>v}|/(4 pi))^(1/3), and M(h)=integral_h^infinity R(v)^2 dv. By layer cake, Hardy-Littlewood and Polya-Szego, for every measurable Omega of volume 4pi R^3/3, integral_Omega f^2 <= (4R^2/pi^2)||grad f||_2^2: rearrange f radially and apply the one-endpoint Dirichlet Poincare inequality to r f(r) on [0,R]. Thus M(0)<=nu pi^2/4 implies nonpositive magnitude energy growth. All levels including the spatial tail must be enclosed.

For a spherical step potential of strength b and radius R, the top whole-space spectral value is zero below q_c=pi^2/4 and (nu/R^2)k^2 above it, q=b R^2/nu=s^2+k^2, s cot s=-k, pi/2<s<pi. dq/dk=2q(k+1)/(q+k)>=2 since q>=1. Therefore k^2<=F(q)=min((q-q_c)_+, (q-q_c)_+^2/4); the linear bound also follows by subtracting the threshold form. Rearrangement gives the same upper bound for arbitrary sets of equal volume. For nonnegative layered potential, allocate viscosity dnu(v)=nu R(v)^2 dv/M(h) on v>h. Every layer then has identical dimensionless strength Q_h=M(h)/nu; integrating the form inequalities gives
    G_layer = inf_{0<=h<=b} [h+(b-h) F(Q_h)/Q_h], b=ess sup V,
where the fraction at zero is zero. Then Y'<=2 G_layer Y. Approximation by simple functions (or integration of the form bound directly) gives the continuous layer result for bounded V with finite M(h) on used thresholds. Otherwise retain any independently justified cutoff or UNKNOWN. Exact rational layer calculations may use q_c lower bound 2467/1000. This is not a proof of PDE-driven layer shrinkage, not a literature novelty claim. Standard rearrangement background https://link.springer.com/article/10.1007/s00208-024-02827-7 . Spherical well matching: https://pro.college-de-france.fr/jean.dalibard/CdF/2021/total_en.pdf (section 3-3).

## 2. Combine rather than assume independent damping

#216 gives G_overlap=q_overlap^2 Y^2/(144 pi^4 nu^3) with q_overlap=3 sqrt(int V^2)*int V f /Y^(3/2). On any common smooth prefix select G(t)=min of NONNEGATIVE VALID UPPER BOUNDS for Y'/(2Y), including G_layer and G_overlap; admit angular/signed high-frequency or ADAPTIVE bounds only when actual full-tail errors and correct trajectory/domain are certified. Do not sum alternative bounds or assume all their premises hold. Unknown routes are omitted, never assigned zero. In exact signed route, positive part of an outward upper bound is safe.

With energy loss measure dE=-U'(t)dt and L=1+log(1+U(0)Y/nu^4), d(log L)/dt<=2G/L. Therefore a sufficient continuation criterion is uniform finite integral of G/(nu Y L) dE on all smooth prefixes. Alternatively, for first-hit doubling intervals [t_j,t_(j+1)], integrate d(log Y)/dt<=2G to get log 2<= integral G/(nu Y) dE. If the energy-weighted mean A_j of G/(nu Y) on each completed doubling cycle is <=K(j+1) for finite full-datum K, energy loss per cycle is >=log 2/[K(j+1)]. Infinitely many doublings would then require infinite energy, contradicting U(0)<infinity. The same argument permits intermittent growth and switching between certified routes; neither route must independently provide finite integral. The necessary additional step is a bound on these means along the SAME full R3 solution, not on independent initial data or a sampled trajectory.

## 3. Negative controls and evidence

Fixed energy concentration obstruction: for w_b=b^(3/2)w(bx) at fixed physical viscosity, V scales as b^(5/2)V_ref(mu), mu=nu/sqrt(b), M(0) scales as sqrt(b)M_ref(0). No energy-only uniform layer cutoff follows. The scalar histories Y=10000/sqrt(1-t), U=1+40000 sqrt(1-t), nu=1, V=16/(1-t) on ball R=sqrt(1-t) have finite integrated Y, U'=-2Y and int V^2<Y/3. Their spectral rate can exceed Y'/(2Y), since the Dirichlet ball test gives (16-pi^2)/(1-t). This is only an obstruction to closing the scalar energy/spectral inequalities, NOT a velocity field or NS singularity.

Actually executed locally:
- 1200 exact rational viscosity allocation/similarity/comparison fixtures; 400 numerical square-well root fixtures; 10 layered potentials on two finite-difference resolutions (20 diagnostics); 256 exact switching prefixes; exact scalar negative control.
- On w from #215/#216, symbolic U=23 pi^(3/2)/4, Y=143 pi^(3/2)/8, X=1253 pi^(3/2)/16, P=-64 sqrt(6) pi^(3/2)/243. Both orientations, 5 concentration values, 3 quadrature resolutions: 30 initial-field diagnostics. At b=65536 opposite orientation changes initial signed rate from negative to positive. No evolution inferred. The distribution quadrature is NOT outward-certified and cannot establish absorption for this field; missing tail/zero-region enclosures must be supplied. Finite-difference diagnostics are not spectral certificates. An empty positive-potential sample was explicitly handled and is not evidence that V vanishes everywhere.
- Tested file SHA256: gate 39504bab8d4f02dea0d2d9e355ea342efaa5ba411022c4dc8696600b12a5a689; Gaussian 029a19ee8df1e4dd3a1e5491c686e6e2083c7b13cd61f3957e9cdb8396936090.
- Reproduce: python research/challenges/drnas_unified_gate.py ; python research/challenges/drnas_unified_gaussian.py (numpy, scipy, sympy).
- native_CORE=NOT_RUN; R3_trajectory=NOT_COMPUTED; analytic_review=PENDING; universal_regularity=UNKNOWN.

Next obligation: integrate interval enclosures for all potential levels and full signed production on each existing residual-certified R3 slab, use the actual error radius and preserve handoff/energy ledger; check #219 cylinder bridge. No activation before compatible independent review and existing CORE route. Do not duplicate the active automated campaign.
