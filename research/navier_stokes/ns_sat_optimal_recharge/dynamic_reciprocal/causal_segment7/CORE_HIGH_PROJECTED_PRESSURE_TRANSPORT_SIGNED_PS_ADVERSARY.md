# CORE four-mode stress of complete projected high pressure/transport square and actual pressure-normalization damping

DOKAZANO for explicit actual smooth finite histories, independent audit requested. Uses exact PS34d7997..., joint high donor/geometry square62e918..., first-gradient commutator8f37e4..., frozen four-mode alpha=133/125 of7d1896..., full signed IBP36b525..., compact localization audit0bca167... . No claim one fixed-datum divergence. No new J_E/A,¾D3. Preserve signed positive and negative squares together; no componentwise estimate.

## 1. Exact full pressure commutator and projection at actual initial modes

Periodic normalized average, same exact four cos rows as prior:
k=(1,-1,0), a=(133/125)(2,2,4);
k=(1,-1,1), a=(-1,3,4);
k=(1,0,0), a=(0,-1,-2);
k=(0,1,0), a=(1,0,2).
Write actual Euler Fourier time coefficients u_n(k)=i^n U_n(k), U_n real. Use exact full recursion U_{n+1}=−Π_k/(n+1) sum_{j=0}^n sum_{m+l=k}(U_j(m)·l)U_{n−j}(l), n=0,1, all generated 8/22/80 modes as in36b525. Pressure p_phys coefficients i^n P_n(k), exact
P_n(k)=−sum_{j=0}^n sum_{m+l=k}(U_j(m)·l)(U_{n−j}(l)·m)/|k|²,
zero k=0.

For full output and full donor T=u·∇, R=u⊗u, C=−⟨H_p,T R⟩. Exact root pressure storage law038774... gives E_p′=C in Euler, E_p=.5||∇p_phys||², since full pressure-force self term cancels. Parity even u0, odd ∇u0; C(0)=0 exactly. Direct rational coefficients:
E_p(0)=1092805892/703125,
C′(0)=E_p″(0)=sum_k |k|²[P_1(k)²−2P_0(k)P_2(k)]
=249128081410788032/2967529296875 > 0.
Approximate display E0 1554.21282418, C′83951.34689 (not used as sign).

First-gradient decomposition8f37e4... with full donor/output (mixed low pressure term0), C=∫∇p·S∇p+∫∇p·[(2 A²+tr(A²)I)u]. Each term zero at initial parity. Exact derivative of first term from same U_0/U_1, P_0/P_1:
sum_{n+j+l=1} sum_{k+m+h=0} P_n(k)P_l(h) [k·U_j(m)](m·h)
=1976633949810592288/80123291015625 >0.
The other derivative by the exact first-gradient equality equals
4749824248280684576/80123291015625 >0.
Both strictly positive; not an assumption that first-gradient terms universally have same sign. The large derivative Reynolds transfer is actual, ~59281.44 vs strain ~24669.90.

Projection Q=rank-one Hess-range tensor Fourier projection. For T R at t0, Fourier coefficient i times actual cubic tensor; set
B_k=sum_{m+n+l=k} (U_0(m)·(n+l))(U_0(n)·k)(U_0(l)·k).
Then exact ||Q(T R)(0)||²=sum_{k≠0} B_k²/|k|^4
=84759792608400503900816/324632867431640625 >0.
This uses all ordered triple terms (no helicity or triad locality shortcut). Even velocity parity implies QG_eff even, QV_H odd at t0 under even filter; cross inner product0, pressure contraction V_H0 zero, though norm QV_H nonzero. Thus positive squared norm source alone is not actual signed input. True C rises at order t, as above.

## 2. Actual compact R³ initial transfer; positive normalized pressure stock derivative

Use true even curl cutoff from7d1896..., L sufficiently large finite, taper same. Origin P′>0 compact strict via prior envelope proof, no retune alpha. The Euler pressure time derivatives up to second order converge in normalized volume to the above periodic values, by the finite-mode/compact envelope CZ modulation argument of36b525: actual u_t from Leray projected divergence-form product, u_tt from both true derivatives, normalized Lp products via L² convergence and higher finite Lp; no L∞ Leray. Pressure gradient is order-one multiplier of Reynolds stress, symbol homogeneous degree1 and globally Lipschitz (smooth on sphere), so for envelope c^n times periodic mode, modulation error ≤C||∇c^n||₂, even zero mode gives only error (symbol value0). Actual pressure gradient jets therefore converge in normalized L² to envelopes c^(n+2) of true periodic jets. E_p,0 pairing c^4, E_p″ pairing c^6, envelope factor tends1. Similar first-gradient C terms and Q(T R) by order-zero Q multiplier on mean-zero TR per (divfree transport), finite derivative jet convergence. The conclusion needs only some sufficiently large finite L; do NOT assert pressure C′ sign on previously failed sampled finite L4π/8π, nor numerical continuation at theoretical radii.

On Euler p=P/Z, p(0)=0, p′>0 tiny from exact four-mode P′/Z≈.000160946 (compact approximate with strict positive margin). Normalized pressure stock Fp=E_p/(cZ)=U E_p/Z², c=Z/U, U constant Euler. Exact
Fp′=(C−4p E_p)/(cZ).
At parity t0 C=p=0, and derivative numerator C′−4p′E0>0 in exact periodic values (4p′E0≈1.0005775 vs C′83951.35). This strict sign also transfers by compact normalization: E0 and C′ both scale plateau volume, hence divide by volume before comparing; p′ already normalized. Thus for one fixed chosen actual compact smooth Euler datum, there is a small positive finite window [δ,2δ] with p>0, p/c increasing, C−4pE_p>0, hence C>0 and Fp′>0 throughout. Both first-gradient derivatives at0 similarly transfer, so both signed C terms positive on this short Euler window. This is actual finite local dynamics via uniform smooth existence, not an extrapolation from an initial scalar field without dynamics.

For positive ν sufficiently small on same fixed compact initial profile, local smooth NS converges to actual Euler on this finite window, pressure and needed derivatives in finite Sobolev norms. Exact initial P visc derivative vanishes by parity; product log derivative 2[p−ν(m+c)] starts negative, then becomes positive and initially increasing, exceeds original product by t≥δ (as in7d1896). Thus all t∈[δ,2δ] are TRUE product and enstrophy growing records from t0; χ>1, ξ>0, and dχ/dt>0 since p/c increasing strictly. No pressure sign clipping assumption: full matched pressure is still negative on short precursor if epsilon small (36b525); PS already removed full clipped jerk exactly. Its pressure source must still be retained.

## 3. Actual high cutoffs and entropy, not using full donor after paying it

Choose standard exact NS spatial dilation u_b(x,t)=b u(bx,b²t), same ν. In base variables U_b=b^-1U,Z_b=bZ,M_Z,b=bM_Z,c_b=b²c. Actual PS output cutoff K^5=C Z²/M_Z has K_b/b=b^-4/5 K. Allowed low donor threshold D^5≤C_D U^-3 choose saturated D, then D_b/b=b^-2/5 D. If using alternative low Reynolds leg gate B^4 U²≤C_B Z, saturated B_b/b=b^-1/4 B. Thus each actual low cutoff disappears relative to the selected base profile as b->infinity; no positive minimum k used on R³, use strong Fourier projection to zero on compact smooth time trajectories in H^m. K′ actual bounded ratio on base true record (M_Z=Z) and its low supported motion contribution tends0; actual high/low pressure-force exchange also tends0 as low ∇p→0. No mask time derivative omitted if computing E_h derivative, exact original movement retained. The source splits D or B do not differentiate a new storage.

For any fixed actual numerical physical epsilon>0, under scaling base entropy uses epsilon/b³ →0. On same compact smooth prefix, weighted theta=(b_log−B_entropy)/Be satisfies ∫rho theta²→0 uniformly, as well as ∫rho|theta|→0. Proof: b_log/log(1/epsilon_base) bounded uniformly and tends1 on rho>0; uniform L¹ density compactness controls arbitrarily small-density mass (36b525); B_entropy/log→1, C0≤1, Be/log→1. Consequently x=Cp/Be=∫theta j →0 uniformly in Euler, since |j|≤||S||∞rho. Also ||theta ω⊗ω||₂²≤||ω||∞² Z ∫rho theta²→0. For positive ν limits first fix selected finite scale and epsilon, or use compact family uniform local smooth bounds; viscosity part of x is bounded by ν times fixed-epsilon gradient terms. Even if epsilon_base->0 with ν, these terms remain controlled: Db/Be≤C A/Z from bounded b/Be, I_F≤4A/Z and Be increasing. Thus x→0 uniformly in the smooth reference ν->0 and epsilon_base->0 limit. This is finite-prefix compactness, NOT a global entropy bound.

High combined unprojected tensor of62e918:
G_eff=−ω⊗ω−AA^T−(1+κY)theta ω⊗ω,
V_H=−ν^-1 sym[u⊗(u_H·∇u)]=−T_H R/(2ν),
W=G_eff+V_H, Y=x/(νc).
Since actual H_h is in range Q, ⟨H_h,QW⟩=⟨H_h,W⟩ exactly. Use one ownership only: after paying low donor, C_h(u_H)/(2ν)=⟨H_h,V_H⟩. If alternative paid low Reynolds legs, use V_HH=−(1-P_B)(T_H R_H)/(2ν) instead, same limit as all low cuts relative vanish, do NOT add both. Actual low geometry selector D_G^5≤C c²/Ξ gives D_G,b/b≤C b^-1/5 (Ξ≥1), hence low gradient also tends0 in base smooth norms. If low velocity product paid, its actual mask |u||u_H|≤a_v ν² c sqrt(U/U0) implies 2ν V_H,L→0 in L² at finite base smooth profile, since actual product≤O(ν²), not because local vorticity small. Thus actual remaining W_R after disjoint low allocations still has same leading high source. Split-square fraction δ0 modifies only finite coefficient of ||H_h||², not the following leading limit.

## 4. Genuine signed combined square, no leading norm double count

Define actual raw pressure-signed inner expression
N_h=−.5 D_h+⟨H_h,Q W⟩
(or actual remaining fraction and W_R as above). The exact one-squared completion is
N_h=−.5||H_h−QW||²+.5||QW||²−.5(D_h−||H_h||²).
Keep same D_h and actual edge. In base variables after sufficiently high dilation and on true active window, as ν->0:
2ν N_h -> C_h(u_H)−(2κ x/c)∫theta ω·H_hω.
Explanation: actual high transport contribution leading C_h/(2ν); all bare geometry and D_h finite in base smooth field, while νY=x/c. Correction tends0 as small base epsilon because x and theta covariance→0; C_h→C uniformly as actual relative high cutoffs→0. C>0 by actual Euler dynamics §2. Thus genuine N_h>0 and can overwhelm raw pressure square D_h on short actual positive-viscosity records by taking ν small in these families. No universal instantaneous sign of N_h or universal cancellation of high tensor.

Moreover 2ν QW -> −Q(T R) plus vanishing centered correction, actual ||Q(TR)||>0 near t0 by §1/2. Hence positive and negative completed norms BOTH have identical leading coefficient order ν^-2, cancel exactly in N_h. The real signed remaining positive source is order ν^-1, not order ν^-2 of a discarded negative norm. This is why bounding only the positive norm badly overpays; our test uses actual signed combination. At initial parity C=0 though Q(TR) nonzero. No counting separate completed square and pressure reaction.

First-gradient alternative8f37e4: as high cutoffs relative vanish, mixed low term→0, two true high terms C_strain and derivative Reynolds transfer retain positive signs on same window. Optional pure strain selector C_const||S_v||_3/√μ_p≤ην fails for sufficiently small ν because finite positive left side for actual smooth high donor/output, μ_p=||H_h||²/||∇p_h||² nonzero finite; ratio invariant under standard dilation. Thus cannot assume that sector absorbs remaining C. No conclusion that actual selector always fails.

## 5. Stronger: actual pressure-stock normalization and activation do not force local absorption

Full PS pressure stock e_h=E_h/(2ν² cZ) and normalization damping ξ(1+2χ)e_h, both exact. Define the actual pressure part of normalized net after this damping:
R_press= ξ/(2ν² c² Z) N_h − ξ(1+2χ)e_h.
This is pressure subledger only (others kept separately, not called total). Multiply by 4ν³ c²Z/ξ on active χ>1:
=2ν N_h−2ν c(1+2χ)E_h.
In true smooth base ν->0 limit with high cutoffs and small epsilon, it tends C−4p E_p>0, EXACT normalized pressure-stock derivative numerator from §2. The exchange/motion terms P_h^ex+M_h^mov in same multiplier tend0 as actual relative low output disappears (K′/K bounded on true records, movement support shrinks); thus even retaining them with true signs does not eliminate strict margin on selected active interval. Activation return ξ_s e_h≥0 there (χ increasing); if κ adaptive, its return stays in full scalar stock, no claim new pressure payment. This directly attacks an unjustified assertion normalization damping necessarily pays high C.

A physical interpretation: in this particular finite history the remaining high net corresponds to an actual *increase* in normalized pressure stock E_p/(cZ); no new dissipation is implied and no separate pressure cost credited.

## 6. Actual full signed PS net integrated on same finite history; all endpoints retained

Let S_p=ξ[K_c+Y+κY²/2+1/(2κ)+e_h] per exact PS. Include all scalar P,Q, activation, geometry, pressure terms exactly; denote N_PS=whole RHS minus all reactions LHS of PS (or joint tensor version), not our pressure subledger alone. Then exact integrated signed identity
int_{s(δ)}^{s(2δ)} N_PS ds = Δ(I+S_p).
For fixed compact base initial field, on chosen smooth short true active window, I=O(ν^-1) uniformly (χ≤C/ν, G1 endpoint and finite log product variation), ξ→1, K_c bounded on this finite prefix. In base ν->0 limits with small epsilon and high output,
ν²(I+S_p) -> (κ/2) x_E²/c_E² + (1/2) E_h,E/(c_E Z_E)
uniformly if fix selected scale,epsilon then ν->0; and with actual high dilation and small epsilon the x term tends0, E_h→E_p as above. Therefore choose sufficiently small epsilon and high dilation so endpoint difference of pressure stock strictly positive (actual Fp grows) and x²/c² difference negligible. Then for small positive ν exact WHOLE signed PS net integral positive order ν^-2 in base normalization, with all scalar and nonlinear tensors retained via exact endpoint, not estimated by separate positive variations. This is not a proof all individual source signs favorable. If using w=1/(1+L_B) bounded positive nonincreasing AC and κ adaptive as prior, same weighted endpoint test via integration by parts ∫w d(I+S_p)=[w(I+S_p)]−∫w_s(I+S_p) and uniform stock convergence. Limit pressure normalized stock increases strictly on true records, x² small, κ bounded, so weighted integral also strictly positive in this finite stress. No use positive endpoint twice.

One may even compare different data at SAME physical U_*,ν_*,epsilon_phys: use generalized exact NS scaling u_tilde=a u(bx,ab t), b=(ν_*/ν)^2 U/U_*, a=(ν_*/ν)^3 U/U*. Then original χ,s,I and e_h dimensionless invariant (E_h scales a^4 b^-1, pressure cutoff transforms to actual base relative tending0), c scales b², Z scales a² b^-1. Allowed D cutoff with fixed physical U has D/b→0; actual K/b ~ b^-1 (a²/b)^1/5→0, B/b for optional low Reynolds gate also tends0: B∼(Z_tilde/U_*²)^1/4∼ν^-1, b∼ν^-2. ε_base=ε_phys/b³→0. Physical t window shrinks ~ν^5, initial H¹/H² blows (36b525). Pressure source leading and full signed pressure stock increase survive this normalized limit, so an upper bound depending ONLY physical energy,viscosity,epsilon,finite horizon cannot control these whole signed PS endpoints uniformly across arbitrary data. This does NOT refute true C(u0,ν,T*) allowed to depend on initial Sobolev data, and no infinite same-data construction.

## Verdict

Actual high transport and actual geometric tensor do NOT have a universal local signed cancellation; both completed norms share a huge leading piece that cancels, leaving real positive high pressure transfer. Even true pressure stock normalization can be overwhelmed on short actual growing records, and full exact signed ledger including endpoints can have positive cumulative recharge. This is a finite actual normalized pressure stock growth mechanism, without fresh unowned energy or pressure. Infinite fixed-data temporal recurrence and required uniform signed record deficit remain OPEN. Prior 2-saddle cost and fixed-datum tail obstructions still apply to preloaded families, no inference about arbitrary later full 3D dynamics. Reserve ¾D3 unchanged.