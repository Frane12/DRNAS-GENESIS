# CORE triple scaling-jet repair and genuine 3D pressure perturbation

Independent continuation of 5d282291 / 64689cd. D=(log(A/Z³))', not prior covariance D. Smooth local NS, no singularity assertion, reserve unchanged.

## Independent fourth temporal jet of double-root witness

At h=1/4 and exact ε root interval [82555817/67108864,41277909/33554432] of previous D=D'=0 repair, use C0_j, λ_j and exact recurrence
 C_j^(r+1)=−½ Σ_{k=0}^r binom(r,k)(−ν)^k [C_{j−1}^(r−k)−C_{j+1}^(r−k)]−νλ_j C_j^(r), r=0,1,2,3.
 All modes |j|≤6 (initial |j|≤2, one addition per derivative) retained. Raw moment jet M_k^(r)=½(−2ν)^r+½Σ_j λ_j^k Σ_{s=0}^r binom(r,s) C_j^(s) C_j^(r−s), k=1,2. For f>0,
 (log f)''''=f''''/f−4f'f'''/f²−3(f''/f)²+12(f')²f''/f³−6(f'/f)^4.
 D'''=log A''''−3log Z''''. Exact BigInt rational interval arithmetic, split previous root interval into four equal rational boxes, gives strict enclosure (0.09516309,0.09517104), in particular requested 0.09515427<D'''<0.09517985. No rounding assumption (exact endpoint comparisons in companion checker).

## Triple deliberate repair: D=D'=D''=0

Allow both ε,h to vary and choose ν as previous exact quotient enforcing D=0. Solve F=(D',D'')=0 via rational interval contraction, not fitted root. Center x0=(118063026/10^8,38830684/10^8), box max-radius r=10^-6 in both coordinates, constant rational preconditioner
 C=[[1.3562,0.6889],[0.6445,−0.1374]] (all finite decimals exact rationals, invertible).
 Full fourth temporal recurrence above, exact interval automatic differentiation wrt ε,h, gives
 ||C F(x0)||∞<5×10^-9,
 ||I−C J_F(box)||∞<0.010403.
 Therefore T=x−CF(x) is a contraction mapping box strictly into itself (5×10^-9+.010403×10^-6<10^-6). Banach fixed point proves unique root in box; F=0 exactly because C invertible. No floating root accepted. Exact positive uniform bounds (rounded outward in companion checker):
 ν>.0424, Z'>.65118,A'>3.45688,P>.46707,GA>2.08889,n>.4974,
 (AV)'>4.79038,(ZΔ²)'>1.0284,K>1.30094,
 1.3875<D'''<1.3984, S_o<−.3086.
 Actual growing record g=Z'/Z∈(.345378,.345400) and n>g exactly on box. This deliberately passes three scaling derivative constraints, but D''' nonzero positive. Orthogonal source negative in this branch, while full n and both physical reaction channels positive. No claim impossible to repair further.

## Genuine 3D pressure and finite-energy R³ repair

Periodic base u=(0,sin x,w(x,y)), as previous exact 2D3C family. Add fixed small σ sin z to first component, i.e. u_σ=(σ sin z,sin x,w(x,y)), still real divergence-free exactly. For nonzero σ, depends on x,y,z and −Δp=tr((Du_σ)²)=2σ cos z * ∂x w, nonzero (each original self trace zero; ε in box ensures ∂x w≠0). Thus pressure is truly nonconstant, actual full 3D initial field.

Tune viscosity via actual scalar moments P,GA,A,Z,B as before, denominator bounded away zero at σ=0 and by continuity. Every finite time-jet expression and parameter derivative involves finite full Fourier convolution with exact Leray projection (all generated modes included) and is smooth in ε,h,σ. The strict contraction interior margin and Jacobian upper <.010403 at σ=0, and all strict signs, persist on same compact rational box for every sufficiently small fixed |σ|>0: uniform continuity. Therefore exact D'=D''=0 root persists under nonzero pressure perturbation, and ν quotient enforces D=0. This is rigorous perturbative existence, NOT an explicitly quantified allowed σ; no exact perturbed decimal root claimed.

For finite energy actual R³, use compact slow-envelope solenoidal localization as in dd457dde. With fixed chosen small σ, normalized jets and their parameter derivatives converge uniformly on compact box, by finite induction in full Leray/projected convolution and cutoff correction (thin transition then large L; high H^s smooth estimates; parameter differentiation inserts finite polynomial factors bounded uniformly). Tune each actual ν_L from localized moments. Hence strict interior contraction and all signs persist at sufficiently large finite support (or use degree, from uniform convergence and boundary margin). Root ε_L,h_L exists in same box with exact D=D'=D''=0. D''' stays positive and n>g, all channels positive. Flat core equals periodic field, so exact nonzero pressure source persists; no artificial 2D reduction. This is actual finite-energy smooth solenoidal R³ initial field, not a numerically rounded or assumed root. Real local NS existence. By strict derivatives, there is short interval with Z'>0 (true M=Z), n>g, both reaction channels growing. Taylor gives D(t)=D'''(0)t³/6+o(t³)>0 and exact local cumulative log(A/Z³) change =∫D=D'''(0)t⁴/24+o(t⁴)>0. Thus no mandatory immediate compensating monotonicity even after passing three derivative constraints, and no record absorption at λ=1. This is finite local cumulative growth, not fixed-data infinite divergence. All prior physical J_E/A and ¾D3 untouched.

Companion scripts independently replay exact rational calculations. Triple checker 16 exact comparisons passed including contraction, n>g and next derivative; double-root fourth jet checker exact encloses requested interval. Standard Banach/continuity arguments are analytic, not finite-panel universal proofs.
