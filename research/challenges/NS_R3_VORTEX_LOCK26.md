# NS R3 VORTEX-LOCK26 — local positive stretching geometry and logarithmic recharge obstruction

Research-only successor to LOCK25 #260, exact head 82327964fded62b698c423a4fa61914f4f9d6ae6, arithmetic audit 47509831957 succeeded. Whole-space unforced incompressible NS, fixed nu>0, smooth finite-energy prefix [t0,T), sufficiently regular H^m data with m large for the standard energy/enstrophy identities and local strong uniqueness. T finite hypothetical maximal smooth time. No claim of literature novelty or global regularity. Existing main, active registry, scheduled orchestration, prior certificates and proof memory unchanged.

## 1. Signed geometry rather than a qualitative vortex count

Let omega=curl u, m=|omega|, xi=omega/m on m>0, S=(grad u+grad u^T)/2. Put G=||omega||2^2=||grad u||2^2, D=||grad omega||2^2, E0=||u(t0)||2^2/2>0. Energy gives integral G dt<=E0/nu; zero E0 is trivial. The exact enstrophy identity is
 (1/2)G'+nu D=I=integral omega.S omega dx.
Using u(x)=(1/(4pi)) integral omega(y) cross (x-y)/|x-y|^3 dy and differentiating the kernel, for e=(x-y)/|x-y| define
 k(x,y)=(xi(x).e) (xi(x) cross e).xi(y).
For any vorticity source f, let S[f]=sym grad curl(-Delta)^(-1) f, linear order-zero Riesz operator. Its contraction by xi(x) on both sides equals
 (3/(4pi)) PV integral [(xi(x).e)(xi(x) cross e).f(y)]/|x-y|^3 dy.
The symmetric contact term vanishes by antisymmetry. This formula applies to non-solenoidal truncated vorticity sources through the convolution operator; only the full omega corresponds to u. For high-source f=omega times an indicator, xi(y) is the original unit direction on its support. Pointwise |k|<= (1/2)|xi(x) cross xi(y)|. Both parallel and antiparallel sources have k=0. Misalignment may have either sign: xi(x)=(0,0,1), e=(3/5,0,4/5), xi(y)=(0,+/-3/5,4/5) give identical angular separation and k=+/-36/125. These are kernel pair values, not the net strain of a physical field, and do not imply that every fragmentation promotes stretching. The positive part k_+ is what is relevant to an upper bound on I. Classical geometric depletion antecedents: Constantin and Fefferman, Direction of vorticity and the problem of global regularity for the Navier-Stokes equations, Indiana Univ. Math. J. 42 (1993); Beirao da Veiga and Berselli (2002), half-Holder directional condition; Berselli, Some geometric constraints and the problem of global regularity for the Navier-Stokes equations, Nonlinearity 22 (2009), DOI 10.1088/0951-7715/22/10/013. See also Beirao da Veiga (2006), DOI 10.3934/cpaa.2006.5.907. This module adapts classical estimates to the rising threshold of LOCK25 and local mass weighting; no claim that its criterion is new.

## 2. Time-adaptive high vorticity and local geometry

Set tau=T-t, tau0=T-t0, Lambda(t)=c nu^(5/6) E0^(-1/3) tau^(-5/6) as in LOCK25 (any fixed c>0 suffices for the estimate below). Choose a fixed length b0>0 and b(t)=b0 (tau/tau0)^(1/4). Let high set H={m>Lambda}. Partition space into disjoint cubes Q of side b, with centers at b times the integer grid shifted by a fixed half-cell; Q* is the concentric cube of triple side. For a pair x in Q, y at distance <=b, y belongs to Q*. The family Q* has universal bounded overlap. Define
 A_Q(t)=ess sup { k(x,y)_+/sqrt(|x-y|) : x in Q intersect H, y in Q* intersect H, 0<|x-y|<=b },
 G_Q^hi(t)=integral_{Q* intersect H} m^2 dx,
 K(t)=sup_Q [A_Q(t)^2 G_Q^hi(t)].
Empty-pair supremum is zero. No time derivatives of the indicators, cubes or b are taken. These quantities are measurable: use countable cubes and the continuity of the kernel away from the diagonal on positive-speed sets, or essential supremum in the rescaled coordinates. On compact smooth prefixes A_Q is finite uniformly, since for two high points the difference of unit directions is bounded by 2||grad omega||inf |x-y|/Lambda, and |k|<=1/2. For the upper estimate we only need the resulting possibly infinite K. Dimensions: A_Q has units L^(-1/2); G_Q^hi has units L^3/time^2; K has units L^2/time^2; K/nu has units inverse time. Under standard NS dilation K scales lambda^2 (scale b0 and the time/energy data consistently), so integral K dt/nu is invariant. No identification of Q with a vortex or assumption of bounded fragment count. This uses a supremum of local products, not a sum over all fragments.

## 3. Estimate every stretching contribution

Split omega=omega_lo+omega_hi at Lambda. Use linearity of S. All C below are finite universal constants from standard inequalities, independent of t, threshold, scales, solution, and grid cardinality; not numerically optimized. Use Riesz L^p boundedness for 1<p<infinity, HLS, and Sobolev.

(a) Low source, all targets: ||S[omega_lo]||6<=C Lambda^(2/3) G^(1/6) by truncation. Holder and interpolation give ||omega||_(12/5)^2<=C G^(3/4) D^(1/4). Therefore
 |I_lo-source|<=C Lambda^(2/3) G^(11/12) D^(1/4)
 <=(nu/4)D+C nu^(-1/3) Lambda^(8/9) G^(2/9) G.
The coefficient of G is integrable up to T by Holder with exponents 9/7 and 9/2, because integral Lambda^(8/7) finite (tau exponent -20/21) and integral G finite. This justifies the use of the relatively fast growing LOCK25 threshold; treating the low-source strain as pointwise bounded by Lambda would be false.

(b) High source, low targets: use ||S[omega_hi]||2<=C sqrt(G), and ||m^2 1_{m<=Lambda}||2<=Lambda sqrt(G), to get |I_hi-source/lo-target|<=C Lambda G. Its coefficient is integrable because Lambda is proportional to tau^-5/6.

(c) High source, high targets, distances >b: by Cauchy and the kernel bound,
 |xi(x).S_far[omega_hi](x) xi(x)|<=C b^(-3/2) sqrt(G).
Indeed integral_{|z|>b}|z|^-6 dz=4pi/(3b^3). Hence |I_far|<=C b^(-3/2) sqrt(G) G, an integrable coefficient by Cauchy in time since integral b^-3 dt finite (tau^-3/4).

(d) High source and target with distances <=b: only an upper bound is needed, hence replace k by k_+. On x in Q intersect H the near contribution is bounded by C A_Q times the order-one-half Riesz potential of |omega|1_{Q* intersect H}. HLS maps L2 to L3. Holder on Q yields
 I_near,Q <= C A_Q sqrt(G_Q^hi) ||omega||_{L3(Q)}^2.
On smooth slices the positive near integral is absolutely convergent at the diagonal by local Lipschitz control of high unit directions; the preceding contraction of the PV is legitimate. The estimate can also be taken first on truncated distances and then passed to the limit. Use a smooth cutoff supported in Q*, equal to one on Q, with gradient O(b^-1); set G_Q=integral_Q* m^2 and D_Q=integral_Q* |grad omega|^2. Ordinary Sobolev/interpolation gives
 ||omega||_{L3(Q)}^2<=C sqrt(G_Q) sqrt(D_Q+b^-2 G_Q).
Bounded overlap and Cauchy for the sum imply
 sum_Q ||omega||_{L3(Q)}^2<=C sqrt(G) sqrt(D+b^-2 G).
Thus
 I_near <= C sqrt(K) sqrt(G) sqrt(D+b^-2 G)
 <=(nu/4)D + C [K/nu + nu/b^2] G.
For the last inequality split the square root and use Young twice. No term of the nonlocal strain has been discarded; only its upper bound used. Positive kernel costs can overestimate actual stretching because signed cancellation is discarded.

Combining, with a universal C and
 R(t)=nu^(-1/3) Lambda^(8/9)G^(2/9)+Lambda+b^(-3/2)sqrt(G)+nu/b^2,
 obtains
 ** (1/2)G' + (nu/2)D <= C [K/nu+R(t)] G, integral_t0^T R(t)dt<infinity. **
The last R term is integrable (tau^-1/2). No uniform bound on D is assumed. The proof uses the full vorticity equation, not an ansatz or assigned scalar pressure. For K infinite the inequality is understood trivially, while on smooth prefixes the actual quantities are finite. Standard Gronwall gives
 log[G(t)/G(t0)] <= C' integral_t0^t K(s)/nu ds + C' integral_t0^T R(s)ds
for nonzero G(t0). If G hits zero the finite-energy flow is zero from that time by uniqueness. A uniform H1 bound yields continuation by standard local strong existence and uniqueness. Therefore integral_t0^T K dt/nu<infinity is sufficient to exclude a finite maximal time T.

## 4. Quantitative necessary logarithmic recharge; a weaker sufficient condition

Independently, Riesz L3 boundedness and Gagliardo-Nirenberg give |I|<=C||omega||3^3<=C G^(3/4)D^(3/4). Young and the enstrophy identity imply G'<=C nu^-3 G^3. If a finite maximal time T exists, bounded H1 would extend, so there is a sequence t_j->T with G(t_j)->infinity. Integrating the differential inequality for G^-2 from any t to that sequence gives
 G(t)>=c nu^(3/2)/sqrt(T-t).
Combining with the logarithmic upper bound from section 3 gives universal c2>0 and finite C_data (may depend on nu, E0, G(t0), tau0, b0 and the chosen threshold constant):
 ** integral_t0^t K(s)/nu ds >= c2 log(tau0/(T-t))-C_data. **
Thus the necessary exposure cannot be merely an arbitrary divergent integral: it must grow at least logarithmically. A sufficient condition for continuation, potentially weaker than integrability of K, is
 ** limsup_(t->T) [(T-t) K(t)/nu] < c2. **
This follows by integrating the pointwise upper bound on a late interval and comparing logarithmic coefficients. In particular (T-t)K(t)/nu->0 suffices even if integral K itself diverges. No numeric c2 asserted. K is an upper-envelope of near positive geometry times local enstrophy, not a lower bound on actual stretching; necessary logarithmic divergence does not say it is sufficient for singularity.

## 5. Relation to structural destruction and limits

A precise conditional version of the user's structural weakening idea is that the local product of positive geometric mismatch and high-vorticity enstrophy loses its scale-critical strength, i.e. (T-t)K/nu tends to zero, or its time integral grows sublogarithmically. This would give continuation for arbitrary shapes and multiplicities with no terminal energy atom assumption. Fragmentation on spatial scales separated by more than b removes those pairs from the near product, and the far interactions are controlled by integrable ordinary energy coefficients. But fragmentation can also create many close pairs with positive k, or high local enstrophy. Mere loss of visible coherence or of each fragment's circulation does not establish the needed condition. For one fixed-shape rescaled profile with circulation coefficient a and radius R, the local geometry/enstrophy product has characteristic scale a^2/R^2 when the relevant pairs and vorticity mass lie inside the threshold and spatial window; this is a scaling observation, not an asymptotic equality for arbitrary thresholds or dynamics. At kinematic R proportional to sqrt(tau) and a->0, the corresponding normalized scale tau*a^2/(nu R^2) vanishes in fixed units; faster shrinking or increased local multiplicity can evade that argument. The exact two opposite-sign pair examples show the geometric intuition must distinguish signs. They are NOT NS trajectories, and positive pair contributions need not survive signed integration. Neither this criterion nor LOCK25 proves that the true dynamics drives K below the required critical rate. Global regularity remains open. Next target: a bound on the time development of this localized positive geometry product using the direction equation, or a more effective cancellation estimate which also handles noncoherent fragment clusters. Do not treat the current criterion as a new independent global proof or assume directional coherence follows from vortex breakup.

## 6. Executed tests and reproducibility

Actually executed local Python/SymPy/Fraction script in this turn, exit code zero: symbolic differentiation of the Biot-Savart kernel (including its sign), exact opposite phase pair +36/125 and -36/125, two local rigid-rotation controls, exact improper radial/time integrals and rational Holder exponents. 512 seeded fixtures each for the angular kernel inequality, sign reversal, local Cauchy sum, Young identities and scale checks (2560 fixtures total). These are algebra and integral checks, not a numerical Navier-Stokes evolution, theorem prover, or native CORE SAT decisions. Local SHA256 829c886d743a78f661a6b783c53b4a43f202a2649971b1f5ab7ab5be65f38fd1, Git blob bef9a9c8ee3dc1f359592eceea22887af0ee7283. Reproduce python research/challenges/ns_r3_vortex_lock26.py. Continuum derivation is separate and independent mathematical review is pending. PR-only reproducibility audit. Native CORE NOT_RUN. Universal regularity UNKNOWN. No main/registry/scheduler changes.
