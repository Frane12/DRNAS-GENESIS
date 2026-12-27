# CORE quantitative initial-cost audit for the two-saddle geometric saturation construction

DOKAZANO, restricted obstruction. This quantifies why the strongest finite-horizon adversarial families 35cf433a81863b54191d15a1f19937c64f8d5eb0 and 9dffcb079f8965dbb4699c2d5c5eb78f9a2a9ce3 cannot simply be nested infinitely in one finite H^(1+sigma) initial datum. It does NOT control arbitrary new dynamically generated packets in full 3D NS. No new J_E/A, 3/4 D3 untouched.

## 1. Initial support vs genuine derivative cost

Take the actual scalar carrier w in a transverse disk of radius r (r<=1 in the reference cell coordinates), smooth and compactly supported. Its horizontal gradient g has mass m=int |g|². The same proof works slice by slice if there is a third coordinate; all masses then include it. For each component on a horizontal x-line inside the containing interval [-r,r], f(-r)=0 and

|f(x)|² <= (x+r) int_{-r}^r |f'|²; hence int |f|² <= 2r² int |f'|².

Thus A_packet=int |D_h² w|² >= m/(2r²). On the 2D3C field, this is a genuine part of A=int |grad omega|², orthogonal to the horizontal donor contribution (different vorticity components), not a newly created dissipation. Writing L=2log(1/r), W=mL gives exactly

A_packet >= (m/2) exp(L) = (m/2) exp(W/m) >= e W/2,

using exp(x)>=e x for x>=0. For a fixed m the dependence is exponential in required W/m; m->0 with W>=w*>0 costs unbounded A_packet. The lower bound is independent of carrier direction or how many oscillations are needed to realize it; actual directional preparation may cost more. The initial density concentration has essential supremum |g|² >= m/(pi r²) (per unit vertical period).

For disjoint transverse disks at t=0, integer derivative energies of individual carriers add exactly. In particular A0 finite implies sum_i m_i exp(L_i)<=2A0, after subtracting the finite donor and ignoring its positive contribution. Consequently sum_i W_i<=2A0/e and W_i->0. The bounded-radii disks can occur arbitrarily close to one another; no uniform separation or equal ratio of radii is assumed.

For any 0<sigma<1 there is also a rigorous fractional lower cost. Each g_i has zero integral on its disk D_i by compact support of w_i. The restricted Gagliardo terms satisfy

int_{D_i x D_i} |g_i(x)-g_i(y)|²/|x-y|^(2+2sigma) dxdy
 >= 2|D_i| m_i/(2r_i)^(2+2sigma)
 = pi 2^(-1-2sigma) m_i r_i^(-2sigma).

Here the numerator double integral is exactly 2|D_i|m_i. Sum over disjoint subsets D_i x D_i of the one full Gagliardo integral, not separate nonlocal norms (no missing cross-term deduction). The horizontal-component passive gradient is separate from donor vorticity. Thus for one fixed H^(1+sigma) initial passive component, sum_i m_i exp(sigma L_i)<infinity, giving sum_i W_i<infinity since exp(sigma L)>=e sigma L. The analogous slice proof bounds horizontal fractional differentiability in an actual cylindrical version by full Sobolev differentiability. For arbitrary compact 3D spherical packets the same proof with d=3 in the kernel yields dimension-adjusted constant and r^(-2sigma) unchanged. These are preparation cost estimates, not an assumption of later regularity.

## 2. Cost of the actual two-saddle saturation target

Use the notation of 35cf433. Real weak growing and strong decaying rates lambda_g>0 and lambda_d>1, lambda_g<lambda_d/16; actual target masses M_g(t)=m_g exp(2lambda_g t), M_d(t)=m_d exp(-2lambda_d t). Initial m_d <=lambda_g m_g/(4lambda_d), m_g=M1 exp(-2lambda_g T). The entire strict finite time construction uses genuine log weights

W_d(t)=Q exp(-2lambda_d t), W_g(t)=r0 Q exp(2lambda_g t),
r0=r_f exp(-2(lambda_d+lambda_g)T), r_f>0.

Here Q=m_d L_d and r0Q=m_g L_g, with r_d=exp(-Q/(2m_d)), r_g=exp(-r0Q/(2m_g)). These identities are exact for the prescribed reference preparation. As proved in 35cf433, the actual weighted integrals approach this model by finite direction and radius choices; no prescribed physical time weight. Even without counting any additional directional accuracy cost,

A_d(0) >= (m_d/2) exp(Q/m_d),
A_g(0) >= (m_g/2) exp(r0 Q/m_g).

If the construction requires terminal decaying packet log weight W_d(T)>=q_*>0, then

Q>=q_* exp(2lambda_d T),
log(2A_d(0)/m_d)>=q_* exp(2lambda_d T)/m_d.

In the actual entropy-dominant approximation, one can require a fixed lower terminal normalized log mass W_d(T)/Z(T)>=h_*>0, with any desired finite margins and with arbitrary positive background. Then q_* = h_* Z(T). For product growth R = log(U(T)Z(T)/(U(0)Z(0))) >= R*, monotone actual U forces Z(T)>=exp(R*)Z(0), including the exact Euler reference with constant U. Therefore the cost of this chosen log-dominant target obeys

log(2A_d(0)/m_d) >= h_* Z(0) exp(R*+2lambda_d T)/m_d.

This is not a necessary condition for all conceivable signed saturation; it is a lower bound for this explicit target and its true leading-log limiting preparation. Finite approximation factors can be made strict, and at finite radius one may impose the above target with safety margins rather than identify actual entropy and model exactly. The stronger requirement Q->infinity to suppress all background and error terms costs still more. m_d<=lambda_g M1 exp(-2lambda_g T)/(4lambda_d) further worsens the exponent when M1 fixed. If a sequence of such preparations uses masses summing to a fixed finite Z0 and requires a fixed nonvanishing initial Q or terminal h_* over its disjoint initial cells, it violates the finite H^(1+sigma) sum from section 1. Enlarging the required duration or record makes the explicit obstruction stronger.

## 3. Actual viscosity activation constraint and scaling audit

At a genuine growing product record chi>1, P-nu A>nu cZ>0, c=Z/U, hence nu A<P. In the actual periodic passive preparation, choose initial packet orientation and approximations sufficiently accurate that P(0)<=2lambda_g m_g, using the strict rate model P_g=lambda_g m_g and P_d=-lambda_d m_d. Then the above exact support estimate yields the necessary activation inequality

nu < 4lambda_g (m_g/m_d) exp(-Q/m_d).

Thus an extreme initial tiny radius also requires strongly reduced viscosity relative to that reference cell donor unless rates/amplitudes changed. This is a genuine necessary condition in this prepared geometry, not an extra dissipation reserve. The simple full-space localization proof transfers only finite positive-nu reference trajectories with strict margins; it does not transfer an infinite set of them simultaneously. The exact support cost applies to the actual compact cutoffs in their plateau region after including the number of cells/slices. The precise P upper and nu inequality above are intentionally stated for the reference data, not asserted with identical constant across an arbitrary cutoff; in a sufficiently long fixed finite modulation plateau the normalized moments converge with strict margins as in 2110e20....

For NS scaling u_tilde(x,t)=a u(bx,ab t), nu_tilde=a nu/b, the exact R³ changes are U_tilde=a² b^(-3)U, Z_tilde=a² b^(-1)Z, A_tilde=a² b A, P_tilde=a³P. In particular nu_tilde A_tilde/P_tilde=nu A/P. Physical support radius becomes r/b, all reference length ratios unchanged. If both U_tilde=U_* and nu_tilde=nu_* are fixed, then

b=(nu_*/nu)² U/U_*, a=(nu_*/nu)³ U/U_*,
Z_tilde=(nu_*/nu)^4 (U/U_*)Z,
A_tilde=(nu_*/nu)^8 (U/U_*)³ A,
T_tilde=T (nu/nu_*)^5 (U_*/U)².

For compact tiled reference fields of the actual construction, U,Z have nonzero lower bounds (donor), so shrinking reference nu at fixed normalized U_*,nu_* cannot hide the large initial H¹/H² cost. It also shrinks physical duration as above for fixed T, so arbitrary reference time T is not a simultaneous arbitrary time statement at two fixed physical parameters. Fixed epsilon in the entropy must be covariantly rescaled when comparing that normalized diagnostic; no restriction on original physical activation chi.

## 4. One fixed actual passive trajectory: finite-time tail bound

There is a stronger mechanism-specific dynamic obstruction. In the exact periodic Euler 2D3C steady horizontal donor, let Lambda=||grad_h v||_infty and vorticity horizontal carrier g_i=grad_h w_i. The actual flow preserves volume; g_i(t)=DX_t^(-T) g_i(0), so |g_i(t)|²<=M_T |g_i(0)|², M_T=exp(2Lambda T). The donor enstrophy Z_h>0 is fixed and hence Z(t)>=Z_h. For any fixed epsilon>0 and all 0<=t<=T, genuine normalized log entropy of each passive gradient alone satisfies

int |g_i(t)|²/Z(t) log(1+|g_i(t)|²/(epsilon Z(t)))
 <= (M_T/Z_h) int |g_i(0)|² [ log(1+|g_i(0)|²/(epsilon Z_h)) + log M_T ].

Supports of the passive Euler packets are exactly disjoint under actual flow. For initial H^(1+sigma), sigma>0, Sobolev embedding of initial g into L^(2+delta) for some delta>0 proves integrability of the log expression and finite mass. Thus summing over any tail of an actual countable disjoint preparation tends uniformly to zero on every fixed finite T. A bounded donor cannot revive infinitely many initially negligible *preassigned* entropy reservoirs to nonvanishing weight on a fixed finite time horizon. This does not claim that infinitesimal tail oscillations or crossing counts are finite.

For actual positive nu in the exact periodic 2D3C subsystem, horizontal eigenflow v(t)=exp(-5nu t)v0 and the gradient of a passive scalar tail solves

(partial_t+v.grad_h-nu Delta_h) g_tail = -(grad_h v)^T g_tail.

For any p>=2, multiply by |g_tail|^(p-2)g_tail and integrate; transport vanishes, diffusion nonnegative, so ||g_tail(t)||_p <= exp(int_0^t ||grad_h v(s)||_infty ds) ||g_tail(0)||_p. This allows physical diffusion overlap with no false independent ownership: initial truncated sums converge in L² and L^(2+delta) of gradients (disjoint support at t=0); their differences remain uniformly small there on each fixed T. The total log integral (including donor) is continuous uniformly under this convergence because |q|² log(1+a|q|²) is dominated in growth and derivative by a polynomial power strictly below 2+delta. More explicitly choose 0<delta'<delta, apply mean value and Holder to bound its integral difference by C(||g-h||_2+||g-h||_(2+delta)) on uniformly bounded L² and L^(2+delta) balls, for a in a compact positive interval. Normalization Z is continuous in L² and stays bounded below by the decaying donor Z_h exp(-10nu T)>0. Thus the actual full entropy difference between complete and truncated passive fields tends uniformly to zero, not an asserted sum of positive disjoint contributions after diffusion. The explicit donor has finite accumulated strain even on infinite time, at most Lambda0/(5nu), but normalized entropy on infinite time cannot be treated by the same Z_h lower bound.

A useful unrelated-to-packet exact initial bound for genuine full R³ fields: Jensen with probability measure rho dx gives

B=int rho log(1+rho/epsilon) <= log(1+int rho²/epsilon)
 <= log(1+C A^(3/2)/(epsilon Z^(3/2))),

using ||omega||_4<=C ||omega||_2^(1/4)||grad omega||_2^(3/4). If desired at active P>nu A, Holder/Sobolev yields P<=C Z^(3/4) A^(3/4), hence A<=C^4 nu^(-4) Z³ and B<=log(1+C'Z³/(epsilon nu^6)). That does not bound B independently of future Z. It is not a new global regularity route by itself.

## Verdict

The previous actual strong finite-time stress uses initial geometric preparation at exponentially tiny radii with a quantifiable derivative cost; one cannot concatenate its nonvanishing log weights into one disjoint initial H^(1+sigma) datum for infinitely many stages. Within its fixed-donor exact passive evolution, the true negligible initial tail stays negligible in the sense above, even with viscous overlap. This is a concrete restriction of the existing CORE construction, not a general bound on emergent full 3D geometric/pressure regeneration. General Navier–Stokes has no established finite uniform integral of strain up to a potential T*, and can create new fine scales from already existing portions; applying the passive tail estimate with an unknown full strain integral would be circular. Nor does excluding these fixed-donor preparations give the required signed record deficit. GLOBAL REGULARITY — OPEN; all previous adverse finite histories retained; no new use of J_E/A or D3.
