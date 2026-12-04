# NS R3 YOYO-LOG02 — angular evolution, exact viscous misalignment, weighted logarithmic shells

Inactive stacked research draft on #217 at 4d3cc3adaec49b602dc804dc1a7a82ef86856629. Unforced incompressible NS on R3, fixed nu>0, smooth finite-energy divergence-free H^s data (s>=7 suffices). Conditional continuation and exact initial-jet obstruction, not universal regularity.

## 1. Direction evolution and two-point law

Let m=|omega|, xi=omega/m on {m>0}, S=sym grad u and G=|grad xi|^2. The curl equation yields
    (partial_t+u.grad-nu Delta-2nu grad(log m).grad) xi
        =(I-xi xi^T) S xi+nu G xi.
The antisymmetric part of grad u annihilates omega, and xi.dot(partial_i xi)=0. Thus diffusion of magnitude and direction is coupled, and there is no immediate scalar maximum principle for alignment.

For two points x,y with nonzero vorticity put a=xi(x), b=xi(y), g=a.b, d=1-g^2; F_x=(I-aa^T) S_x a and similarly F_y. Let L be the two-point operator with time derivative once, both advections, both Laplacians with coefficient -nu, and both -2nu grad(log m) drifts. Exact product/chain rules yield
    L d = -2g(F_x.b+a.F_y) -2nu g^2(G_x+G_y)
             +2nu (|grad_x g|^2+|grad_y g|^2).
Since |grad_x g|^2 <= d G_x and similarly at y, the last two terms are at most 2nu(2d-1)(G_x+G_y), nonpositive for d<=1/2 at the operator level. This is not a pointwise monotonicity statement in time, as L contains both diffusion and drift.

The reaction can be estimated without differentiating direction at its zeros. Put S0=(S_x+S_y)/2, Delta=(S_x-S_y)/2. For |g|<1 let v=(a+b)/sqrt(2(1+g)), w=(a-b)/sqrt(2(1-g)), orthonormal. Then
    F_x.b+a.F_y = d(v.S0.v-w.S0.w)-g tr[Delta(aa^T-bb^T)].
The rank-two matrix aa^T-bb^T has eigenvalues +/-sqrt(d) (and 0). Therefore
    L d <= 2 spread(S0) d + 2 ||S_x-S_y||op sqrt(d)
              +2nu(2d-1)(G_x+G_y),
with spread(S0)=lambda_max-lambda_min. At |g|=1 the reaction bound extends by continuity. This shows an angular damping term in a near-aligned regime but leaves nonlocal strain increments and magnitude drift unclosed. No global maximum principle is claimed.

## 2. Exact initial-jet obstruction to unconditional alignment

Take real epsilon, psi=exp(-|X|^2)(1+epsilon x z^3), u=(partial_y psi,-partial_x psi,0). This is a Schwartz solenoidal field on R3 and hence admissible smooth finite-energy NS initial data. At z=0 its vorticity is vertical, and the horizontal components of both (omega.grad)u and (u.grad)omega vanish: u_z=0, omega_h=0 on the plane, partial_z u=0 there. At y=z=0, omega_z=4(1-x^2) exp(-x^2), Delta omega_x=6 epsilon (1-2x^2) exp(-x^2), Delta omega_y=0. At x=0 and x=1/2 both omega_z>0. The vorticity equation thus gives horizontal derivatives of their unit directions at fixed spatial points, respectively (3epsilon nu/2,0) and (epsilon nu,0). Local smooth existence makes these actual initial time derivatives of a genuine NS solution, not merely imposed velocity-gradient histories. Consequently
    |xi(0,t) cross xi((1/2,0,0),t)| = |epsilon| nu t/2 + o(t)
as t decreases to 0 from above. Its squared value has leading coefficient epsilon^2 nu^2/4. The pressure is not independently prescribed; its curl is zero, with the velocity governed by full NS. This proves viscosity can locally increase an initially zero angle even without initial transverse stretching/advection. It does NOT disprove a time-averaged coherence bound, a full-data constant, or global regularity. It is an initial jet, not a numerically evolved trajectory.

## 3. Weighted pair averages instead of pointwise angular coherence

Keep U=||u||2^2, Y=||omega||2^2, D=||grad m||2^2. For a nonzero finite-energy field Y,D>0, since D=0 implies m constant a.e. and m in L2 implies m=0. Define ell=sqrt(Y/D), fix a length R>0 and magnitude threshold M>0. For j>=0 put r_j=R 4^-j and H_j={(x,y): r_j/4<|x-y|<=r_j, m(x)>M, m(y)>M}. Define
    P_j^0 = int_Hj m(x)^2 m(y) |x-y|^-3 dxdy,
    P_j = int_Hj m(x)^2 m(y) |xi(x) cross xi(y)| |x-y|^-3 dxdy,
    alpha_j=P_j/P_j^0 if P_j^0>0, else 0.
Then 0<=alpha_j<=1. These are weighted pair averages, not arbitrary sampling, nor signed cancellations. The Biot-Savart strain estimate controls the high-high stretching on the near region by C sum_j P_j. For the annular kernel K_j(z)=|z|^-3 1_{r_j/4<|z|<=r_j}, ||K_j||1=4 pi log 4, ||K_j||2^2=(4 pi/3)(64-1) r_j^-3. Young convolution, Holder and Sobolev give
    P_j^0 <= C ||m||3^3 <= C Y^(3/4) D^(3/4),
    P_j^0 <= Y ||K_j||2 sqrt(Y) <= C Y^(3/2) r_j^(-3/2).
Consequently with w_j=min(sqrt(r_j/ell),ell/r_j) and B=sum_j alpha_j w_j/sqrt(r_j),
    sum_j P_j <= C Y sqrt(D) B.
The identity follows by inserting sqrt(r_j) into each of the two bounds; the constant C is uniform over all scales. The full infinite sum is required; any practical truncation must bound the omitted near-field tail. For the far region r>R the stretching is bounded by C R^(-3/2) Y^(3/2). On weak vorticity x, use M Y as in #217; on strong x with weak y, Calderon-Zygmund and Holder give C M^(1/3)Y^(5/6)sqrt(D), absorbed using nu D/2 plus C M^(2/3)Y^(5/3)/nu. This yields
    Y'/2 + (nu/2) D <= C Y sqrt(D) B
                       + C[R^-3/2 Y^(3/2) + M Y + (M^(2/3)/nu)Y^(5/3)].
The same reasoning applies to all pairs with M=0 by omitting the weak contribution. The nonnegative angular absolute value may overestimate signed stretching.

## 4. Logarithmic weighted shell criterion

Sufficient assumption: B(t)^2 <= K [1+log_+(R/ell(t))] for finite constant K (units length^-1). It does not impose a pointwise angular modulus. Since log_+(R/ell)<=log(e+R^2 D/Y), the absorption argument of #217 section 3 applies with a=C sqrt(K), and absorbs the remaining nu D/2. For example after dividing by Y, put x=D/Y and b=16 a^2 Y/nu^2; use log(e+R^2 x)<=log(e+R^2 b)+x/b and Young. The resulting bound is
    Y' <= C Y^2 [1+log(1+Y/Y_*)] + C(Y+Y^(3/2)+Y^(5/3))
with any fixed Y_*>0, constants dependent on parameters. Gronwall for L=1+log(1+Y/Y_*) and finite energy clock integral Y dt<=U(0)/(2nu) bounds L on every finite interval, because Y^(1/2),Y^(2/3) are integrable on finite time. Standard H1 continuation excludes finite maximal smooth time under the assumption. Independently, if int_0^T Y B^2 dt<infinity, ordinary Young absorption directly gives an alternative sufficient criterion.

The prior pointwise high-high hypothesis |sin theta|<=A sqrt(r log(eR/r)) implies alpha_j<=A sqrt(r_j log(eR/r_j)) by monotonicity of r log(eR/r) on (0,R]. If ell=R4^-k for integer k>=0, w_j=4^(j-k) for j<=k, 2^(k-j) for j>=k. Thus sum_j sqrt(1+j) w_j<= (13/3)sqrt(1+k): for j<=k-1 bound sqrt(1+j)<=sqrt(1+k), and for j>=k bound sqrt(1+j)<=sqrt(1+k)(1+j-k), then sum geometric series. If r_(k+1)<ell<=r_k, weights are bounded by 4^(j-k) for j<=k, 2^(k+1-j) otherwise. This gives another finite universal constant multiplying sqrt(1+k). If ell>R, weights decay as 2^-j sqrt(R/ell). Hence B<=C A sqrt(1+log_+(R/ell)); the weighted criterion is implied by the earlier pointwise criterion. No claim of strict separation for actual NS solutions is made. As a synthetic shell sequence, alpha_j=1 at one very fine j>k and zero elsewhere gives B=1/sqrt(ell), independent of how fine that isolated shell is, whereas alpha_j/sqrt(r_j) can be arbitrarily large. This illustrates the weaker demand on individual shells, not the realizability of arbitrary shell sequences by NS. The weights alone do not ensure decay of contribution from unaligned fine shells, because 1/sqrt(r_j) cancels the near-field weight. That is a remaining obligation.

## 5. Evidence and next obligation

Actual local Python/SymPy/Fraction replay PASS: exact solenoidal initial-jet identities, 1275 on-grid weights, 1000 off-grid weights, 25 finite weighted envelope sums, 160 isolated-shell fixtures, 64 convolution scaling fixtures (2524 finite arithmetic fixtures). The infinite-series estimate is the analytic geometric sum, not inferred from finite tests. Source SHA256 ee7fc6aa1d577a4a34baf57969aa648f565217dfe2550614c20ff9427ad389f1, Git blob 299bd6cf7aa6f28bf86fc28643a68ffc00658a83 verified identical. Reproduce python research/challenges/ns_r3_yoyo_log02.py (SymPy). No continuous R3 trajectory, numerical B(t), or native SAT solve. Independent analytic review PENDING; universal_regularity UNKNOWN. No novelty or optimality claimed. Geometric depletion background: https://www.nature.com/articles/s41598-021-87774-y and https://www.aimsciences.org/article/doi/10.3934/cpaa.2006.5.907 .

Next: exploit the two-point law to bound weighted pair production including strain increments, moving strong-region thresholds and magnitude drifts, or certify B on actual smooth slabs with full spatial tails. In particular do not infer universal alignment from dissipation of kinetic energy, and do not assume weighted averages remain bounded from finite initial-jet checks. No change to scheduler, main, registry or existing certificates; existing reviewed CORE gate required before activation.
