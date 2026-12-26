# Full logarithmic-memory bridge: closest-distance potential, actual Hessian A and critical power-memory action

25 December 2026. **Exact new potential giving the original joint matrix A; unconditional energy-clock control of the full history exponent with precisely a squared logarithmic distance loss on the strong-memory set; signed second/third material balance of the logarithmically weighted full Hessian.** The velocity-weighted source and relation between the two logarithms of the scheme remain open. No global regularity claim. This is a continuation of JOINT-CAUSAL-DYNAMIC-STORAGE-LEDGER.md and STRONG-CAUSAL-MEMORY-GRADIENT-PRESSURE-LEDGER.md. Work on one existing sufficiently smooth unforced solenoidal R³ NS trajectory, Z=||ω||², E=||u||²/2, E'=-νZ. No finite D3, universal turning time or exponential integrability assumed; constants below are uniform for every finite T in the smooth lifetime.

## 1. The original matrix A is the exact Hessian of a nonnegative physical-history potential

Keep material pair locations x,x', rho=|y|, y=x−x', n=y/rho, relative velocity d=u(x)−u(x'), q=n·d, w=(|u(x)|+|u(x')|)/2, D=D₂. Define s=min_{0<=r<=t}rho(r)>0 following these SAME material labels, M=s^-3, beta=M rho³−1, Bp=M−rho^-3, a=log(1+beta). No reset at a crossing or return. M' (material derivative, denoted D M below) =−3q/rho^4 on new compression records and zero otherwise.

Define the new nonnegative pair potential
U(y,M)= M rho²/2+1/rho−(3/2)M^(1/3)
       = (M/2)(rho−s)²(1+2s/rho)>=0.
The factorization follows from t³−3t+2=(t−1)²(t+2) with t=rho/s. U vanishes on the actual closest-distance record. At fixed M,
∇_y U=Bp y,
K=∇_y² U=Bp I+3rho^-3 nn^T =3rho^-3 A,
A=nn^T+(beta/3)I.
Thus the complete previous storage density w rho^-3 d^TA d is **one third of w times the actual material quadratic form of this potential Hessian**. The cubic derivative is independent of M:
T_U[d,d,d]=∇_y³U[d,d,d]=3rho^-4 q(3|d|²−5q²).
It is precisely the previous signed mean-speed two-point geometric/pressure kernel, not an arbitrary model. The same exponential history that enters A enters a quadratic potential in y, so its third spatial derivative is exactly zero at fixed history. We retain all M derivative terms because the history is not spatially constant.

U_M=(rho²−s²)/2 is zero at the active memory record. Hence the full material derivative, with no reset, is
D U=Bp y·d=Bp rho q,
and D U=0 wherever D M is nonzero. Let F=δA_u=−δ∇p+νδΔu be the actual relative material acceleration, J=D F the actual relative material jerk (retain all pressure and viscosity derivatives). Then
D²U=K[d,d]+Bp y·F+(D M)rho q.
On the active compression record (D M)rho q=−3rho^-3 q², exactly canceling the radial K term there. Off record no such correction. The full third material derivative is, distributionally in time along the labels,
D³U=T_U[d,d,d]+3K[d,F]+Bp y·J
       +(D M)(|d|²+y·F)+D[(D M)rho q].
The derivative of the last, signed reflection term must NOT be deleted (it can include switching impulses). Proof: D K[d,d]=T_U[d,d,d]+(D M)|d|²+2K[d,F]. Furthermore D(Bp y·F)=K[d,F]+(D M)y·F+Bp y·J. These give the identity directly. Pressure comes from the same Poisson solution. The exact K[d,F] term contains the previous relative pressure/viscosity correction with the full exponential history, not the artificial log a alone.

## 2. Unconditional critical POWER memory, with a square-logarithmic loss from the energy clock

Fix any R>0. Choose a smooth positive nonincreasing f_R(rho) with
f_R(rho)=rho^(-3/2)/(1+log(R/rho)), 0<rho<=R,
constant for rho>=2R,
scaled as R^(-3/2) times one dimensionless smooth profile. Such extension exists: multiply the derivative of the given formula beyond rho=R by a smooth nonnegative cutoff equal to one near R and supported before e^(1/6)R (where the derivative is still negative), integrate to a constant. This is an observable, not a cut of the physical equation or a modification of M. Define
m_f(t)=max_{0<=r<=t} f_R(rho(r)), b_f=m_f−f_R(rho)>=0.
This uses the original closest-distance history. For current rho<=R, m_f=f_R(s) exactly through arbitrary excursions outside and inside the ball. The exact reflection term D m_f=f_R' q on new records of f_R, zero otherwise. Thus D b_f=D m_f−f_R' q and
|D b_f| <= |f_R' q|, b_f D m_f=0.
There is no loss of sign in the actual equality and no assumption on b_f's later discharge.

The angular longitudinal segment Jensen bound ∫_{S²}∫(q/rho)² dx dσ <= (4π/15)Z. Hence
∫_0^T ||D b_f||²_{pair} dt <= C_f E0/ν,
 C_f=(4π/15)∫_0^∞ rho^4 |f_R'(rho)|² d rho <∞,
where C_f is independent of R by exact scaling. On rho<=R,
rho f_R'=f_R(-3/2+1/(1+log(R/rho))),
so the inner part of the radial integral <=(9/4)∫_0^R d rho/[rho(1+log(R/rho))²]=9/4. The outer extension has fixed finite dimensionless cost. This is the **critical exponent 3/2**: without the logarithmic denominator the radial integral would diverge. No exponential estimate is assumed. By volume preservation and b_f(0)=0,
||b_f(t)||²_{pair}<= t C_f E0/ν,
∫_0^T ||b_f||² dt<= (T²/2)C_f E0/ν.
These integrate over full pair label space, or equivalently current pairs, and are uniform through arbitrary reactivations. Energy budget used is the original ν∫Z<=E0, never D3. The reflection identity also gives
D(b_f²)=−2 b_f f_R' q,
D²(b_f²)=2(D b_f)²−2 b_f[f_R''q²+f_R'((|d|²−q²)/rho+n·F)]
in the time-distribution sense: b_f D² m_f=0 as a product, since integration by parts is supported at b_f=0 and D b_f=0 there a.e. Thus the power observable itself retains pressure/geometry/viscosity and actual signed reflection. It is not a reset model.

For rho<=R, define ell_R(s)=1+log(R/s), s<=rho; m_f=√M/ell_R(s).
Since −rho f_R'/f_R>=1/2 inside R,
 f_R(rho)/f_R(s) <= sqrt(s/rho).
Therefore b_f>= f_R(s)(1−sqrt(s/rho)). On the genuinely strong-memory sector beta>=1, s/rho<=(1/2)^(1/3) and
**M/ell_R(s)² <= (1−2^(-1/6))^(-2) b_f².**
This is a new unconditional bound for the full remembered exponent M with a **squared logarithmic loss** in the actual historical minimum distance, on the strong set (including arbitrarily large beta). It replaces mere control of log(1+beta) on sets of high memory. In particular for every t<=T the L¹(pair, rho<=R,beta>=1) norm on the left is <= the explicit constant times t C_f E0/ν. As a separate application, the original speed-weighted stock S_pair divided by ell_R(s)² has a closed cumulative part on beta>=1 where w|d|²<=K0: K_y<=3M I, so its time integral there is <= c K0 (1−2^(-1/6))^(-2) C_f T² E0/(2ν). No bound on beta on that subset. This is a stock/exposure bound, not a derivative or assertion of a bounded w|d|² on all pairs.

The strong memory spatial gradient is tied exactly to the same power variable on rho<=R:
∇_X b_f = [k(s)/3] (√M/ell_R(s)) ∇_X a,
k(s)=3/2−1/ell_R(s) in [1/2,3/2).
Here ∂_X rho=0 and the true gradient of s is the actual past minimizing-distance gradient. On beta>=1,
rho^-3 ell_R(s)^(-2) |∇_X beta|²/beta
 = (M/ell_R(s)²) ((1+beta)/beta)|∇_X a|²
 <=72 |∇_X b_f|².
Thus no separate exponential multiplier is needed for this strong weighted mixed-gradient term; it is a quadratic gradient of the power-memory variable. But section 2 only bounds b_f and its material time action, **not** ∇_X b_f in L². The already retained square can be expressed EXACTLY in the new power variable: with B=1+beta/3, h=√B∇_X a from the previous note, set sigma=(k(s)/3)√M/(ell_R(s)√B)>0, b_X=∇_X b_f=sigma h. On off-record strips define G_X to be the other signed drivers of h (strain, relative geometry and speed gradient; retain ∇_X mu on the full weak equation). Then D b_X−(D sigma)h−sigma G_X=sigma F_X, where F_X=(3√B/rho)(n·z_j)_j is the exact longitudinal forcing from the prior square. Consequently its unused fraction has the exact density re-expression
(2cν/9)chi w/rho |F_X|² = 2cν chi w rho² ell_R(s)² [B/(k(s)²(1+beta))] |D b_X−(D sigma)h−sigma G_X|².
The coefficient B/(1+beta) lies in [1/3,1], k(s) is bounded away from zero. The transverse square remains unallocated; reflection remains in the weak equation when passing across records. This is the actual joint square in temporal power-memory variables, not a second copy, and not a proof of finite total action from kinetic energy. No new viscosity term or finite gradient is inferred from power-memory exposure.

## 3. Nonnegative logarithmically weighted FULL matrix potential, uniform without D3

Extend ell_R(s) as a smooth positive function outside s<=R, bounded away from zero there (only rho<=R will be tested). Let λ_R=ell_R(s)^(-2) and V_R=λ_R U>=0. This is not a normalization used to assert a fake physical brake: the exact full history M is retained inside U, and the precise log-square loss is displayed.

By Taylor expansion of U at the true closest ρ=s (or its factorization),
U<=(3/2)M(rho−s)². Since (1−s/rho)<=2(1−sqrt(s/rho)), we obtain the unconditional **full potential bound**
**V_R <= 6 rho² b_f² for rho<=R.**
Thus for any smooth pair cutoff 0<=chi<=1 with support rho<=R,
∫∫chi V_R<= 6R² t C_f E0/ν.
This bound includes arbitrarily large beta and accumulation from past compression, no uniform w or Z needed. Because D λ_R is supported on closest-distance compression and U=D U=0 there, exactly
D V_R=λ_R D U, D² V_R=λ_R D² U.
On the support of D λ_R the second derivative D² U is zero a.e. as well (D U is absolutely continuous and zero there; alternatively use the full record cancellation in section 1). In weak material time differentiation, D³ V_R=λ_R D³ U, with the product of the reflection distribution defined by the product rule; the time variable coefficient must remain INSIDE integration by parts on that distribution. All these statements are on the same minimizing history, without reset. At fixed history ∇_y² V_R=λ_R K exactly.

For any smooth nonnegative time test η compactly supported in (0,T), integrate the second derivative of chi V_R along labels:
∫ η [chi λ_R(3rho^-3 d^TA d + Bp y·F + (D M)rho q)
          +2(D chi)D V_R+ V_R D²chi]
=∫ η'' chi V_R.
All integrals are over pairs and time. The cutoff may move subject to its support staying inside R, and every cutoff derivative is included. This is a **closed signed cumulative full-Hessian / relative-acceleration estimate with the log² history loss**, not an estimate of pressure alone:
the RHS is <= 6R² C_f E0/ν ∫_0^T t (η'')_+ dt.
The exact reflected record term is itself nonpositive and can be bounded once from E0:
∫ chi λ_R (−D M)rho q <= 0 (q<0), while
∫ chi λ_R |(D M)rho q| <= (2π/5)R² E0/ν,
where λ_R<=1 on support, |(D M)rho q|=3rho^-3 q² on actual records, and the same angular Jensen bound was used. Thus the actual full positive quadratic A term PLUS signed relative pressure/viscous acceleration and moving cutoff terms (with reflection put on RHS) has upper bound
R² E0/ν [6 C_f∫ t(η'')_+ + (2π/5)||η||∞].
This is an unconditional finite-energy statement of the joint dynamics, including nonzero positive source after individual maxima. It does NOT prove the positive A term alone finite; the signed acceleration term is integral to the result. These are uses of the same original kinetic clock, so combine coefficients, do not claim independent reserves.

The corresponding third material derivative is equally exact:
∫ η [chi λ_R (T_U[d,d,d]+3K[d,F]+Bp y·J
            +(D M)(|d|²+y·F)+D[(D M)rho q])
          +3(D chi)D²V_R+3(D²chi)D V_R+(D³chi)V_R]
=−∫ η''' chi V_R.
The absolute value of this ENTIRE signed integral is bounded by 6R² C_f E0/ν ∫ t|η'''|. This includes the full A relative-pressure/viscosity term 3K[d,F], the new-record boundary impulses, pressure jerk and moving cutoff derivatives together, before any inequality. It is not necessary to assume H' or the relative pressure sign is negative. At no stage did we replace pressure by an external independent force.

For sufficient smooth-strip regularity these are material distribution identities: work first in initial labels off the diagonal, use weak time tests, then integrate. At fixed smooth strip the inverse flow is bi-Lipschitz and acceleration/jerk smooth, so pair increments are O(rho); integrals with the displayed kernels are locally integrable in rho. The finite-energy derivative/potential estimates and smooth-strip Sobolev norms justify removal of label/space cutoffs, including the reflected term. No bi-Lipschitz bound is used in the numerical constants up to a hypothetical singular time.

## 4. Multiscale sum and full speed-weighted coupling (no hidden loss or spurious proof)

For dyadic R_j=2^-j R0 with smooth annular partition chi_j supported in rho<=R_j covering a near region, apply the above with the SAME original history M in every annulus, ell_{R_j}(s)=1+log(R_j/s) and corresponding f_{R_j}. The sum ∑R_j²=(4/3)R0² is finite. Thus the signed entire second-order or third-order source identities, including moving cutoff terms, are uniformly bounded in finite partial sums and converge as distributions because ∑chi_j V_{R_j} is integrable. This uses one energy clock with summable coefficients; no repetition of physical dissipation. It neither asserts absolute convergence of individual pressure/jerk contributions nor bounds sums of unweighted positive memory terms. On each annulus ell_{R_j}(s) is comparable to 1+a/3 up to fixed additive constants, because rho is comparable to R_j; the squared-log loss is the actual pair history. It is NOT automatically bounded by the enstrophy-record logarithm L=log(M_enstrophy/Z0). No bound on relative pair minimum in terms of global enstrophy records has been assumed.

For the requested original velocity-weighted source, keep w *inside* the material product and let W=chi w. Then
D²(W V_R)= W λ_R (K[d,d]+Bp y·F+(D M)rho q)
         +2(D W)D V_R +(D²W)V_R.
The analogous exact third-order formula is
D³(W V_R)=W D³V_R+3(D W)D²V_R+3(D²W)D V_R+(D³W)V_R.
Consequently the weighted pressure and acceleration terms are paired with D w, D²w, D³w and the actual moving radial cutoff, not isolated from them. For w=(r+s_speed)/2 the true material speed derivatives are calculated from endpoint accelerations:
D w=(xi_U·A_U+xi_V·A_V)/2,
D²w=[(|A_U|²−(xi_U·A_U)²)/r+xi_U·D A_U + analogous V]/2,
and D³w is the full derivative of this with D xi_U=(I−xi_U xi_U^T)A_U/r (regularize near zero as earlier). D A_U=−∇(D_t p)+(∇u)^T∇p+ν(Δ D_t u−2 sum_j ∂j u·∇∂j u−(Δu)·∇u); same for V. Hence the coupled velocity, pressure and viscosity terms remain exact and signed. The relative-pressure term of the original stock is (2c/3)w K[d,−δ∇p], and the mean-speed term is (c/3)(D w)_pressure K[d,d]; both retain the same A, along with their exact ratios in the derivative. The same full unallocated viscous square and its transverse remainder from the previous notes are retained, not counted anew. The products above do not establish an energy bound on ∫chi w V_R, or on all the endpoint derivative/jerk terms with these weights. The previous strong mixed-gradient estimate now has the exact power-variable interpretation in section 2 but no proven remaining D3 budget.

**Status:** exact nonnegative history potential, actual Hessian A, complete pressure/geometric cubic/relative-jerk coupling, energy-only critical power-memory bound with log² denominator, full signed log-weighted Hessian and acceleration histories (including all reflection terms) are closed as stated. The missing step is to remove the historical log loss or relate it to the global record L **and simultaneously control the actual velocity-weighted source and gradient action**, without assuming what the proof needs. We have not proved that missing estimate, d(J_++F)/dt<=CZ, or global regularity. Neither numerical observation nor finite algebraic regression fills it. The bridge is genuine but precise about its scope.

Companion JS: 512 exact rational checks of potential factorization, Hessian, cubic/force derivative and actual active-record reflection cancellation. They verify the algebraic formulas, not the continuum conclusions, which follow above.
