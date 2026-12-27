# Continuum quadratic-brake counterexample at fixed energy and viscosity
24 December 2026. **Static and local-time theorem, not a singularity or disproof of global regularity.** For every E_*>0, nu_*>0, K>0 and support radius r_*>0, there is a real divergence-free C_c^infinity initial velocity on R³, supported in a ball of radius <=r_*, with E=E_*, viscosity nu_*, and H(0)>0, Q(0)>K, Q'(0)>0, Q''(0)>0, using the corrected Q of QUADRATIC-BRAKE.md. All inequalities persist on some positive time interval by classical local smooth existence and continuity. This does not claim uniform interval length, repeated recharging, a single datum with unbounded Q, or failure of a per-data cumulative bound.

## 1. Literal exact periodic witness
Normalized spatial means on (R/2pi Z)^3. For each k below take the listed real and imaginary parts of the coefficient of exp(i k·x), and the conjugate coefficient at -k:
    k=(1,1,0) : (1,-1,1) + i(4,-4,1)
    k=(2,0,1) : (0,-1,0) + i(1,-1,-2)
    k=(3,1,1) : (2,-7,1) + i(0,2,-2).
Each k·u_hat=0 exactly. E=105, Z=1578. The accompanying independent BigInt rational replay uses direct full Fourier advective convolution and Leray projection, not the earlier Lamb-vector implementation or finite differences. It computes u_t,u_tt,u_ttt on 12,30,54 nonzero output modes, with no truncation. Using V=nu Q (so the polynomial remains defined algebraically at nu=0), the full exact polynomial coefficients in ascending powers of nu are:
    H=[498,-15642],
    V=[2905/69169,-91245/69169],
    V'=[1903616702/1800953253,2453686/18191447,-77308744/18191447],
    V''=[682078282856/157883568513,-1676352594323632/16577774693865,-77398611412/4784350561,-182034859728/4784350561].
Here the derivatives are physical time derivatives with nu fixed per solution; nu=0 is used for polynomial evaluation only. Degrees <=1,1,2,3 follow from w, z, y degrees <=1,2,3, respectively, and E',E'',Z',Z'' at the fixed initial field. The independent replayer checked nu=0,1,2,3,4 (more than enough distinct values), nu=83/260700, nu=83/26070000, and nu=1/50 against the table exactly. Every coefficient is rational; no numerical interpolation uncertainty.

For 0<nu<=1/50, lower bound each polynomial by its constant term plus the negative coefficients evaluated at 1/50 (discard positive nonconstant terms). Exact lower bounds:
    H>=4629/25,
    V>=10801/691690,
    V'>=1187847047336/1125595783125,
    V''>=118683897911495837/51805545918328125.
All strictly positive. Thus Q=V/nu grows without bound as nu->0; positive Q',Q'' persist at t=0. At nu=83/260700 Q≈130.597; at nu=83/26070000 Q≈13190.28. This is a true continuum viscosity result obtained from exact polynomials, NOT finite-grid SAT extrapolation. For any fixed chosen nu strict inequalities are open with respect to the finitely many Fourier coefficients; if desired a rational arbitrarily small extra solenoidal Fourier pair outside the plane of the three wavevectors gives a genuinely three-directional initial field on the torus preserving strict inequalities. The construction below already yields compactly supported genuinely 3D R³ velocities.

## 2. Transfer full third-order temporal jets to R³
Fix any one chosen periodic witness (and nu>0), with all target inequalities strict. Let chi_R be a smooth cutoff equal to 1 in [-R,R]^3, vanishing outside [-R-R^(1/2),R+R^(1/2)]^3, with uniformly bounded derivatives of each fixed order. The transition layer has volume O(R^(5/2))=o(R³). Choose R through integer box periods. The periodic mean-free solenoidal velocity u has a smooth bounded periodic vector potential A_u. Set U_R=curl(chi_R A_u), real smooth compact support and div U_R=0.

For every fixed integer k>=0 and 1<p<infinity,
    ||U_R-chi_R u||_{W^{k,p}(R³)}=o(R^(3/p)),
    ||U_R||_{W^{k,p}}=O(R^(3/p)).
The same two assertions hold with U_R and u replaced by their successive true Navier-Stokes time derivatives w=u_t, z=u_tt, y=u_ttt. Proof:

(i) If f is a smooth periodic vector field of zero mean, decompose f=b+grad p per periodic Leray. Both b,p are smooth periodic; b divergence-free mean-zero has a bounded periodic vector potential. Full-space Leray is bounded in W^{k,p} for 1<p<infinity (Riesz transforms, commutation with derivatives). Since chi_R grad p=grad(chi_R p)-p grad chi_R and the latter term is supported in the transition layer, its full-space projection is o(R^(3/p)). Compare chi_R b to curl(chi_R A_b), which is divergence-free and differs by another transition-layer error. Hence
    ||LER_R³(chi_R f)-chi_R LER_T³ f||_{W^{k,p}}=o(R^(3/p)).
No assumption of local equality of the pressures.

(ii) If x_R,y_R approximate chi_R x,chi_R y in W^{k,p} with these bounds for all fixed k,p, then (x_R·grad)y_R approximates chi_R (x·grad)y with the same o(R^(3/p)) W^{k,p} error. Expand the products and derivatives; use Holder with exponent 2p for each error-product (using the estimates with k+1); the chi_R²-chi_R discrepancy is confined to the transition layer. Likewise Delta x_R approximates chi_R Delta x. This is why a mere unnormalized L² error claim would not suffice for the nonlinear higher jets.

(iii) Apply (i)-(ii) successively to the exact full differentiated NS equations in QUADRATIC-BRAKE.md for w,z,y. Each periodic advective product x·grad y has zero spatial mean for div x=0, so step (i) applies. All U_R temporal derivatives are computed from the actual full-space pressure/Leray, not independently prescribed. Induction gives the stated W^{k,p} estimates through y.

Now all normalized quadratic inner products defining E,Z,H,H',H'' converge, after division by (2R)^3, to the periodic means: use p=2, fixed finite k, Cauchy-Schwarz, and transition-layer volume. The time derivatives of E,Z used in Q' and Q'' converge by the exact energy/enstrophy identities. Q,Q',Q'' are homogeneous of degree zero with respect to that common volume factor, and their denominators stay positive after volume normalization. Consequently the three strict signs and Q>K survive for sufficiently large R. H/(2R)^3 tends to strictly positive periodic H, so strict H also survives. Each U_R is legitimate initial data; this argument only transfers jets and their immediate signs, not the entire future periodic trajectory.

## 3. Fix energy, viscosity, and concentrate support
With nu chosen in step 1 and R large, scale amplitude and time by s=nu_*/nu:
    u_s(t,x)=s U_R(s t,x), viscosity s nu.
Then E->s²E, Z->s²Z, H->s³H, Q unchanged as a function of rescaled time, Q'->sQ', Q''->s²Q''. Apply standard spatial NS scaling at fixed viscosity:
    u_lambda(t,x)=lambda u_s(lambda² t,lambda x),
    E->lambda^-1 E, Z->lambda Z, H->lambda³ H, Q unchanged, Q'->lambda²Q', Q''->lambda^4Q''.
Choose lambda=s² E(U_R)/E_* to fix E exactly. Q strict signs survive both transformations. For fixed chosen nu and increasing R, E(U_R)~(2R)^3 E_periodic, lambda grows like R³. The initial support radius after scaling is bounded by sqrt(3)(R+R^(1/2))/lambda=O(R^-2). Thus even arbitrary initial spatial concentration can coexist with the stated signs at fixed E,nu. The initial enstrophy grows without bound along this family (not along one temporal trajectory).

## 4. Scientific meaning
The universally forbidden instantaneous sign pattern does not exist: there are rigorously admissible full-space smooth data of arbitrarily large Q, with Q'>0,Q''>0 simultaneously, even fixing energy and viscosity. This rules out a globally valid purely static cap on Q depending only on E,nu, or a pointwise monotonicity/concavity argument. It does NOT rule out a time-integrated signed brake depending on the full fixed initial datum. The huge changes in spatial scales and time horizons must not be interpreted as successive records of one fluid. The actual cumulative analysis and existing record criterion remain open.
