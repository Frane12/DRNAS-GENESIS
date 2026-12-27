# Exact material energy ledger and deformation-recharge cost (25 December 2026)

**Scope:** full unforced incompressible 3D Navier–Stokes on R³, ν>0, smooth H^m (m sufficiently large) finite-energy decaying solution on each compact interval of its maximal smooth lifetime. Unit density; all energy quantities are consistently per unit density. No assumption of existence through a potential singular time, monotone stretching, one-way transfer, or a numerical cutoff. Classical algebraic identities and a rigorous necessary cost for material histories; **not** a proof of global regularity. Existing signed spectral sectors unchanged.

## 1. Exact ledger on material parcels

Let A=∇u, S=(A+Aᵀ)/2, e=|u|²/2, d=2ν S:S ≥0 and J=p u−2ν S u. The momentum law is D_t u = −∇p+∇·(2νS). Since div u=0, D_t e = −div J−d. In particular use the stress form 2ν|S|² for local irreversible mechanical dissipation. The alternative ν|∇u|² local formula changes the diffusive flux; its global integral is identical, not an additional dissipation.

Let X(t,a) be the material flow, det D_a X=1. For a smooth bounded material set V(t)=X(t,V0), with outward normal n,

E_V(t)−E_V(s) = −∫_s^t ∫_{∂V(r)} J·n dσ dr − c_V(s,t),
c_V(s,t)=∫_s^t∫_{V(r)}d dx dr ≥0.

Adjacent parcel interfaces have opposite normals. All signed pressure work and viscous transport cancel exactly when summing a partition (or by smooth material partitions of unity and passage to the limit), with the exterior flux vanishing globally under the stated decay. For all space,
E(t)+∫_0^t∫d=E0, and ∫d=ν Z, Z=||ω||². Thus the sum of irreversible costs over *any disjoint collection of material space-time tubes*, including time-dependent collections on different intervals, never exceeds E0. Overlapping tubes must use a partition or be charged only once. The pressure flux may locally recharge a parcel; it is not an additional global source or sink. Exact pullback: e(X(t,a),t)=e(a,0)−∫_0^t(div J+d)(X(r,a),r)dr. Corresponding parcel integration is physically meaningful even though individual trajectories have no finite volume.

## 2. Strain work has an exact, direction-resolved energy price

For any unit direction ξ (including vorticity direction where nonzero), define α=ξᵀ S ξ and R=S−(3α/2)(ξξᵀ−I/3). Trace S=0. Thus R:(ξξᵀ−I/3)=0, ||ξξᵀ−I/3||²=2/3 and

**d=3ν α²+2ν||R||².**

In particular every unit direction's physical strain history obeys 3ν∫ α² da dt ≤ E0, for any one measurable direction choice per material space-time point. This is not a bound for a simultaneous sum over multiple choices. Exact identity verified separately using 256 nonzero integer trace-free symmetric matrices and integer nonzero direction vectors, clearing denominators (see audit below). The identity is proved by orthogonality, independent of the audit.

## 3. Complete deformation map and reactivation cost

For any starting instant s let F(t,s,a)=D_x X(t;s,x)|_{x=X(s,a)} be the relative material deformation gradient. F_t=A(X(t,a),t)F, det F=1. For any initially nonzero line element ℓ, its length satisfies d log|Fℓ|/dt=α with ξ=Fℓ/|Fℓ|. This is actual material deformation, not an imposed alignment. For a material label a and interval I=[s,t], τ=t−s>0, write g_I(a)=log(|F(t,s,a)ℓ|/|ℓ|). Cauchy–Schwarz gives

∫_I d(X(r,a),r) dr ≥ 3ν g_I(a)²/τ.

Both stretching and compression are charged. Reversible rotation does not appear in α. For the entire map, eigenvalues of FFᵀ are σ_i², where σ_i>0 are singular values. Put l_i=log σ_i, sum_i l_i=0. From (FFᵀ)_t=A FFᵀ+FFᵀ Aᵀ, almost everywhere l_i′=ξ_iᵀSξ_i in an orthonormal eigenbasis; at repeated eigenvalues choose a basis diagonalizing the projected derivative on that eigenspace. These locally absolutely continuous eigenvalue logs start at zero; ∑(l_i′)²≤||S||². Accordingly

**∫_I d(X(r,a),r) dr ≥ (2ν/τ)∑_i log²σ_i(F(t,s,a)).**

In particular if σ_max≥exp(g)>1 then ∑l_i²≥(3/2)g² (trace zero and the other two sum to −g). Thus the sharp directional factor 3ν also prices a net maximum-stretch event with no prescribed direction. The estimate applies to each relative map; even if the net deformation over a full YOYO cycle cancels, split actual stretching/compression intervals and charge each on its own duration.

## 4. Inadmissible histories excluded by the global account

Let (A_n,I_n) be a finite/countable set of disjoint material label-time tubes; sets A_n may vary and shrink, intervals may overlap only when their material labels do not. Assume actual relative deformation on each tube has σ_max(F(t_n,s_n,a))≥exp(g_n)>1 for a∈A_n, with τ_n=t_n−s_n. By nonnegative summation of the same d,

**3ν ∑_n |A_n| g_n² / τ_n ≤ ∑_n c_n ≤ E0.**

More generally integrate the full three singular-value logs in section 3 without imposing a common g_n. This is a true prohibition: any proposed history for which this sum exceeds E0 (including any divergent series) cannot be realized by this smooth NS trajectory. In particular positive material volume, repeated fixed positive net log stretching and an infinite number of disjoint episodes in finite time are impossible. Shrinking volumes and increasingly short episodes must obey the exact tradeoff. Almost every material label has finite accumulated ∫_0^T |S(X(r,a),r)|²dr on a finite lifetime T by Tonelli; consequently its material line stretches have finite log variations, ≤sqrt(T∫|S|²). No uniform bound on exceptional labels follows, and an individual point has zero material volume. This correctly preserves the global account without erasing possible concentration on a null set.

## 5. Vorticity is not merely passive material line stretching

Write z=|ω|², α=ω·Sω/z where z>0 (define 0 otherwise), P=∫α z. The full vorticity equation gives D_t z=2αz+νΔz−2ν|∇ω|². The material enstrophy ledger is exactly

( Z_V(t)−Z_V(s) )/2 + ν∫_I∫_V|∇ω|² − (ν/2)∫_I∫_{∂V}∂_n z = G_V=∫_I∫_V α z.

Pressure determines S through the original momentum law; there is no independent pressure choice. The last boundary term matters: viscous vorticity transport is not kinetic energy dissipation. From the same d=3να²+2ν||R||² identity,

**c_V · ∫_I∫_V z² ≥ 3ν G_V².**

The net stretching G_V is signed; no early absolute values of fluxes or nonlinear decompositions. This gives another necessary price whenever the local enstrophy history, diffusion flux and concentration are measured. It shares the *same* c_V with section 4, not a second payment. The physical mechanism of recovering alignment is constrained by this entire signed history, but the inequality does not control ∫z² uniformly as scales shrink.

## 6. Global record linkage, no duplicated debit

Z′=2H where H=P−ν||∇ω||². M(t)=max_{r≤t}Z(r), L=log(M/Z0), record set A={Z=M,H>0}, J_r=∫_A H²/M³. On each complete dyadic record block [t_n,t_{n+1}] with M doubling, ∫_A 2H/Z=log 2. Let c_n be its full physical energy loss ∫νZ; Cauchy–Schwarz gives c_n ΔJ_r,n ≥ ν(log2)²/4. This is the same c_n=∫∫d, so it must **not** be counted in addition to the tube costs. If tube action a_n is the section 3 lower bound summed on disjoint tubes inside the block, then c_n≥max(a_n, ν(log2)²/(4ΔJ_r,n)); the necessary budget ∑_n max(…)≤E0 is valid without double spending. No summation across inequivalent representations of the same dissipation.

Already proved infinite-record consequence: by applying Cauchy–Schwarz on tail blocks m≤n<N, ΔJ_tail ≥ (ν(log2)²/4)(N−m)²/(∑_{n=m}^{N−1} c_n). As ∑c_n≤E0, tail energy goes to zero; then liminf J_r(t_N)/N² is arbitrarily large. This is compatible with the new parcel cost and establishes the exact mathematical target: an independent upper O(1+L²) would rule out divergent enstrophy. The remaining densely coupled active spectral sector is still open. In a hypothetical concentration scenario the active material volumes may shrink much faster than the duration, or vorticity may be fed through diffusive and stretching terms with no lower bound for the net relative material map. We have **not** proved that one of these tube costs must diverge for every hypothetical singularity. Tracking particles does not establish a pointwise uniform bound. No claim of global regularity.

## Exact independent arithmetic check

For S integer symmetric trace zero, w integer nonzero, n=w·w, q=wᵀ S w, define R_scaled=2 n² S−3q wwᵀ+qn I. Then compare 4 n⁴||S||²=6q²n²+||R_scaled||² using BigInts. 256/256 checks, all with q≠0, deterministic S and w entries v_j=((i(17+12j)+13j²) mod 23)−11, i=1,…,256, j=0,…,7; S rows (v0,v1,v2),(v1,v3,v4),(v2,v4,−v0−v3), w=(v5,v6,v7). No floating-point tolerance.
