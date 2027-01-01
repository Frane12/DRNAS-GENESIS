# Zajednički vektorski odziv: potpisana kutna ograda

Status: exact on every smooth prefix (for continuum passive propagator); numerical tests below are periodic finite Galerkin controls, not a global regularity theorem. No use of the reserved 3/4 D3.

For A=grad u, S=sym A, w=curl u, q=tr A², P=w·Sw, take the already defined G=(P,sqrt(2/9) q w)/( |A|²+lambda²)^(3/2), so |G|²=tr Phi_lambda. Freeze lambda on a complete record. Full chain:

 (D_t - nu Delta)G = R := DG[-A²-H_p] - nu sum_i D²G[partial_i A,partial_i A].

Let U(t,s) be the actual scalar advection-diffusion propagator, acting on each vector component. For smooth unforced 3DNS, with positive mass-one kernel K(t,x;s,y), at exactly the same receiver (t,x) define

 B = integral_a^t U(t,s)R(s) ds,
 M = integral_a^t U(t,s)|R(s)| ds.

The Duhamel law G(t)=U(t,a)G(a)+B gives |B| <= M. For M>0, set dmu=K|R| dsdy, and e(s,y)=R/|R| wherever |R|>0. Then the following identity is exact:

 |B|² = M² - (1/2) integral integral |e(z)-e(z')|² dmu(z)dmu(z').   (1)

Proof: |e|=1 mu-a.e.; expand the square, apply Fubini, and use B=integral e dmu. For M=0 both sides are zero. Thus 0<=D<=1 for D=(1/(2M²)) times the double integral; |B|=M sqrt(1-D). This includes cancellation in space, across times, and among all four components (the stretching scalar and three signed q omega components). It uses the same receiver kernel and direction, not independent maximal coordinates. It does NOT prove D bounded away from 0, or prove that M sqrt(1-D) is summable. Constant e on the contributing set makes D=0.

Furthermore for any partition of the history into disjoint windows B=B_old+B_recent, exactly |B|²=|B_old|²+|B_recent|²+2 B_old·B_recent. For any partition into physical pieces, the same identity holds for all signed cross terms. No absolute maxima of separate pieces may be inserted as actual work. At a nonzero B use n=B/|B|; then |B|=sum_l n·B_l. All these statements are rotation invariant (the last three components transform as a spatial vector under proper rotations).

From the earlier record lemma (ff9053b) the peak h=|G| must reach at least c X_j^{-3}. The scale-jump contraction is Q0=(2/17)^(3/2)<1/8 for late records with the same lambda convention and proven |A|<=lambda. Define C_j=sup_{t in I_j,x}|B(t,x)|. Contractivity of U in vector L∞ gives S_j<=B_j+C_j and B_{j+1}<=Q0(B_j+C_j), where B_j is peak amplitude at the start of the record. Consequently sum_{j=k}^n C_j >= (1-Q0) sum_{j=k}^n S_j - B_k >= c(1-Q0) sum X_j^-3-B_k. This is a necessary lower bound on the signed vector (not unsigned component) response. Combining with (1), a sufficient missing upper criterion for all-branch closure is C_j=O(R_j^-3) on sufficiently late records: convolution by Q0<1/8 gives S_j=O(R_j^-3), requiring X_j >= c R_j and contradicting sum X_j/R_j<infty. For bounded X only, sum C_j<infty suffices. Neither upper criterion is established here. Numerically computed |B|/M on a Fourier-projected observer is diagnostic, not positivity-preserving certified (its kernel is not an exact continuum positive kernel). The physical, velocity cutoff, and observation defects are separately replayed.

A sharp limitation: at any smooth point with R(a,x) != 0, as h↓0, B(a+h,x)/h -> R(a,x) and M(a+h,x)/h -> |R(a,x)| by strong continuity of the passive evolution and continuous forcing. Hence D(a+h,x)->0. A universal positive angular loss on *arbitrarily short* windows cannot be true even for the full physical source. This does not rule out a record-scale or cumulative angular-loss bound; those must exploit the actual (same-fluid) renewal times and geometry rather than a pointwise angle assumption.

In bounded-X branch A the preceding low/mixed and far/high-tail estimates and the old-age Nash estimate from ff9053b still apply, componentwise or in vector norm. For the recent unpaid source R_hi use exactly (1) with the kernel restricted to the recent window and R_hi (same physical source split, not a new PDE). If the discarded signed response is <= epsilon_j, then C_j <= epsilon_j + sup_{t,x} M_hi sqrt(1-D_hi). On bounded X, a block estimate making this last contribution smaller than the necessary positive average would exclude the branch. A constant angular deficit D_hi>=delta alone is not enough: a sustained positive coherent fraction can still supply all records. This is the remaining joint physical target.

## Independent full-vector replay (NEMESIS numerical)

Same genuine unforced periodic seven-pair field as cb4b68f. nu=0.02, T=0.142, no reinjection/reset of the velocity, 2pi periodic box. Reproduce native snapshots using the already committed signed_recent_control/refine/lean_refine.py:

```
python lean_refine.py --mode solve --N 48 --dt .0005 --T .142 --nodes .08 .12 --out n48snap.npz
python lean_refine.py --mode solve --N 64 --dt .001 --T .142 --nodes .08 .12 --out n64snap.npz
```

Snapshot SHA256: N48 `2a153666db938ab208f2333d06b47d9699a31da9974edf07c5714335cd73e33a`; N64 `fa77f890904b44a2ace60c85c537b65bd6ad225cea141b0924349e81ee68dce3`. At t=.12, mean enstrophy 260.2840621701 and 260.2863019345. First record t=.1415 and .142 respectively, so comparison window .12–.141 is entirely on fixed lambda=128, a diagnostic scale not the severe analytical natural scale.

Each step advances the velocity and the actual advective/diffusive propagator with common RK4 stages. For the observer G^P=P_obs G, exact projected source is P_obs DG[A_t]-L_obs G^P. Independently evaluate all pressure Hessian entries, all three full gradient derivatives in the viscous chain, and the nonlinear geometry on the actual native state; source R_phys=DG[-A²-H]-nu sum D²G. Separately compute the residual e=ut+u·grad u+grad p−nu Delta u and R_e=DG[grad e]. Third source is the observation defect R_obs=F_exact−P_obs(R_phys+R_e). Each four-vector forcing is propagated independently along the same actual velocity; initial vector evolves passively. Endpoints of the sources are linearly interpolated in time. No scalar amplitude differentiation and no division by |G| in the source. `delta` in the inherited command metadata is unused. At each time choose receiver x maximizing |G^P−U_obs G^P(a)|, and project every separate response on n=(G^P−U_obs G^P(a))/norm at that receiver. `physical`, `e`, `observation` are these **signed** contributions. Global sup closure = norm of actual vector minus all reconstructed vectors. Receiver may differ across grids; within each run all source vectors use the *same* receiver. This is a finite projected observer, not the exact positive semigroup; source products for Q>=4K+1 are resolved before projection, where K=floor((N−1)/3). N64/Q80 is a deliberately coarser observation control (80<85, alias risk in pressure source); Q96 is the valid pressure-product refinement. Non-polynomial G and |R| still have observation quadrature error; Q96 need not be continuum converged.

```
python vector_window.py --snapshot n48snap.npz --Q 64 --dt .001 --t0 .12 --t1 .141 --out v48dt.json
python vector_window.py --snapshot n48snap.npz --Q 64 --dt .0005 --t0 .12 --t1 .141 --out v48half.json
python vector_window.py --snapshot n64snap.npz --Q 80 --dt .001 --t0 .12 --t1 .141 --out v64dt.json
python vector_coherence.py --snapshot n48snap.npz --Q 64 --dt .001 --t0 .12 --t1 .141 --out v48q64coh.json
python vector_coherence.py --snapshot n64snap.npz --Q 96 --dt .001 --t0 .12 --t1 .141 --out v64q96coh.json
python check.py v48dt.json v48half.json v64dt.json v48q64coh.json v64q96coh.json
```

The coherence run adds one independent scalar advective-diffusion replay of P_obs|R_phys|, producing M_phys evaluated at the same receiver as B_phys. Ratio norm(B_phys)/M_phys approximates the continuum directional coherence, not an exact positivity certificate on the projected grid. M is not the independent global maximum of source magnitudes. No absolute maxima of separately propagated vectors are treated as the actual sum.

| run | N | Q | K_obs | dt | actual norm | physical signed | e signed | observation signed | maximum closure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v48dt.json | 48 | 64 | 24 | 0.001 | 0.006460057165 | +0.007581010493 | -0.001115785164 | -5.58208987e-06 | 1.42e-06 |
| v48half.json | 48 | 64 | 24 | 0.0005 | 0.006460057297 | +0.007581137643 | -0.001115609009 | -5.574826797e-06 | 3.574e-07 |
| v64dt.json | 64 | 80 | 29 | 0.001 | 0.007496881757 | +0.007887354837 | -0.0003870392526 | -3.770359295e-06 | 1.423e-06 |
| v48q64coh.json | 48 | 64 | 24 | 0.001 | 0.006460057165 | +0.007581010493 | -0.001115785164 | -5.58208987e-06 | 1.42e-06 |
| v64q96coh.json | 64 | 96 | 37 | 0.001 | 0.007400091866 | +0.007863490729 | -0.0004674215878 | +3.59399946e-06 | 1.375e-06 |

At N48, halving dt changes the final actual norm by 1.33e-10 and lowers vector sup closure by a factor 3.973. At N64/Q96, projection residual still opposes the physical return (-0.0004674) and observation defect is only +3.594e-6 at the selected receiver. The physical response vector is not three independent maxima. Relative size of the full physical source remains positive near the record. Other grid maxima are not the same receiver and differences between finite grids have not been interval-bounded.

Critical angular diagnostic: N48/Q64 yielded norm(B_phys)=0.00758362240133 and M_phys=0.00756352992230, hence ratio 1.00265649, impossible for an exact positive propagator. This is a discovered observation-projection artifact, not super-coherence. N64/Q96 gives norm(B_phys)=0.00786392310774 and M_phys=0.00786725471005, ratio 0.999576522888, squared loss D=0.000846774891; valid-looking but still not positivity-certified. It exhibits near-perfect reinforcement at the strongest late receiver instead of substantial angular suppression. The observation grid must not be used by itself to certify (1).

## Positive diagnostic (independent discrete propagator)

Re-use identical full NS velocity states and identical physical source R; do not modify the velocity solver. For the response only, use explicit upwind advection with central diffusion and SSPRK2. With spatial step dx, each Euler step has nonnegative coefficients when h(sum|u_i|/dx+6nu/dx²)<=1 and row sum one; convex combinations and linear interpolation of vector+norm forcing preserve |B|<=M. Therefore this discrete inequality is independently provable, including all three spatial axes, at every grid point at every step. Time subcycling is specified by the maximum endpoint CFL; no interpolation of the native dynamics changes the velocity itself. The observer has numerical diffusion and is not certified to converge to the continuous value at these grids. It is an independent sanity check on the physical directional-coherence diagnosis, not a proof of continuous angular loss.

```
python positive_observer.py --snapshot n48snap.npz --Q 64 --dt .001 --receiver 57 28 63 --out positive48.json
python positive_observer.py --snapshot n64snap.npz --Q 96 --dt .001 --receiver 86 43 93 --out positive64.json
```

| positive observer | physical norm at spectral receiver | M at same receiver | ratio | max triangle violation | max CFL |
|---|---:|---:|---:|---:|---:|
| N48/Q64 | 0.007102211746 | 0.007110622089 | 0.9988172141 | 0 | 0.42298 |
| N64/Q96 | 0.007356231002 | 0.007366307609 | 0.9986320681 | 0 | 0.64406 |

PASS: vector algebra and independent time-step replay; positive observer zero triangle violation on both grids, all recorded times. REFINE: observer positivity and compensation are separate questions; spectral N48 angular ratio failed while Q96 and positive observers point to almost complete constructive alignment at the selected late receiver. We cannot expect substantial instantaneous angular suppression everywhere. In this example the *full signed physical source* can stay coherent over a late window. The cumulative limitation must therefore control the actual amount of its regeneration, or longer-window inter-record cross terms, rather than suppose the directions automatically cancel. This is a finite periodical control only; the true natural scale and the all-branch bound remain OPEN. The 3/4 D3 reserve is untouched.
