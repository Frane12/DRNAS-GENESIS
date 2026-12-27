# CORE regenerated-self pressure and material temporal jerk: exact four-mode family, arbitrary quadratic separation on actual finite R³ records

DOKAZANO for explicit finite families, independent audit requested. Uses true passive ω_o=(advective heat evolution of initial ω0), ω_r=ω−ω_o, u_r=curl(-Δ)^(-1)ω_r, H_rr=∇²(-Δ)^(-1)tr(∇u_r)^2 (bab3d792..., 5caf34d...). No regenerated field prescribed at time0. No claim one fixed fluid regenerates infinitely. No new J_E/A,¾D3.

## 0. A genuine failure of earlier candidate (preserved)

For all exact periodic 2D3C steady horizontal eigenflow references used in 35cf433..., ea9982..., the vertical vorticity component ω_z satisfies the passive equation exactly (horizontal donor vorticity transported/diffused with no stretching component). Thus (ω_r)_z=0. Both ω_r and its reconstruction are independent of vertical coordinate, so u_r=curl L^-1ω_r has only vertical velocity, ∇u_r a rank-one nilpotent matrix. Consequently tr(∇u_r)^2=0 and H_rr=0 identically in these reference histories, even though ω_r can be large. Those pressure recurrences cannot be relabeled as regenerated self-pressure. Full-space localization can introduce small additional 3D terms but no established strong H_rr sign from that prior test.

## 1. Exact genuine 3D reference Fourier search (finite rational verification)

On periodic torus with normalized average, take u_alpha=2 sum_j a_j cos(k_j·x), Fourier coefficient a_j at both ±k_j. Let alpha>0 multiply only first vector. Exact rows:

k=(1,-1,0), a=alpha*(2,2,4)
k=(1,-1,1), a=(-1,3,4)
k=(1,0,0), a=(0,-1,-2)
k=(0,1,0), a=(1,0,2).

All k·a=0. The field is even under x->−x, ω odd, q=ω·∇u=Sω even. Then P=int ω·q=0 and Cp=int b j−pB=0 for every epsilon>0, exactly. Let v1=curl L^-1 q0, and H1=∇²L^-1 tr(∇v1)^2, with L=−Δ. This is the actual first regenerated-self pressure coefficient, not full pressure of u0. Calculated exact polynomials:

U=72+48 alpha²,
Z=176+96 alpha²,
A=488+192 alpha²,
||q0||²=424+896 alpha²,
−int ω0·H_p(0)ω0=−176−50176 alpha²/45,
P'_Euler(0)=248−9856 alpha²/45,
Crr_num=−int ω0·H1ω0=−2464/9+354304 alpha²/135.

The P′ identity is exact from D_tq=−H_p ω and D_t ω=q (Euler), hence P′=||q||²−int ω H_p ω. With p=P/Z, p′=P′/Z at t0. In particular P′>0 and tends to zero as alpha² increases up to 1395/1232. Crr_num is strictly positive uniformly near that endpoint (even at alpha²=1 it is 317344/135). Choose alpha²<1395/1232 sufficiently close to that root, arbitrarily small positive p′, with Crr_num/Z uniformly positive. Rational alpha itself can be chosen arbitrarily close from below, so finite-mode data can have rational coefficients.

Reproducible exact pseudocode (ordered convolution, all terms, no additional cutoff). Use integer-vector polys in alpha and exact rational scalars. Assign real even u_k=a_j, B_k=k×u_k (actual omega_k=i B_k), q_k=−sum_{m+n=k}(B_m·n)u_n, V_k=k×q_k/|k|² for k≠0 (actual Fourier v1=i V_k), zero at k=0. T_k=−sum_{m+n=k}(k·B_m)(k·B_n). For any real amplitude coefficient sequence W_k with actual velocity i^h W_k, pressure contraction numerator is

C(W,h)=sum_{m,n, k=m+n≠0} (−1)^(h+1) (W_m·n)(W_n·m) T_{−k}/|k|².

T_{−k}=T_k by parity. Full pressure C0=C(u,0), regenerated Crr_num=C(V,1). Powers of alpha tracked exactly in each mode convolution, all denominators positive integer |k|² and V denominators. For ||q||² use sum_k q_k·q_k. This reproduces the above polynomials (all other powers exactly zero). No physical phase assumption beyond actual displayed cos field.

## 2. Transfer to actual smooth finite-energy R³ initial field, parity EXACT

Fix one chosen alpha below endpoint. A periodic vector potential a_per=curl L^-1u_per is odd; curl a_per=u_per. Choose real even compact smooth cutoff c_L with cube plateau of side 2L (integer periods), taper thickness sqrt L and derivative bounds O(L^-j/2). Actual u_L=curl(c_L a_per) is smooth compact solenoidal and globally even, so actual P(0)=Cp(0)=0 EXACTLY, not just close. Let V_L be plateau volume. Initial normalized U_L/V_L,Z_L/V_L,A_L/V_L,||q_L||²/V_L converge to periodic values by plateau dominance and uniform fixed finite derivatives. q_L equals q_per on plateau and differs from c_L q_per by o(V_L^(1/p)) in any finite Lp; taper volume o(V_L), bounded derivatives.

For v1_L=curl L^-1 q_L, its gradient is bounded order-zero CZ multiplier on Lp; no L∞ Leray bound. q_per has mean zero from int (ω·∇)u=0, finite nonzero modes. For each fixed nonzero k and bounded CZ symbol m(ξ) continuous at k, Plancherel difference m(D)[c_L exp(ikx)]−c_L m(k)exp(ikx) divided by sqrt V_L tends0: Fourier mass of c_L concentrates at zero since ||grad c_L||²/V_L->0, and use continuity plus boundedness. Finite sum yields true ∇v1_L approximates c_L∇v1_per in normalized L². Uniform normalized higher finite Lp bounds by CZ and actual q_L bounds give normalized L4 convergence by interpolation. Therefore tr(∇v1_L)^2 converges to c_L² tr(∇v1_per)^2 in normalized L². The periodic trace source has zero mean (v1 divergence-free). Apply same multiplier modulation argument to Hess L^-1 (c_L² source) and the true difference: H1_L converges to c_L² H1_per in normalized L². Repeat with actual u_L for H_p(0). Contract with actual ω_L² (bounded normalized L² and plateau exact). Hence true R³ Crr_num_L/V_L and true P′_Euler,L/V_L converge to the above exact positive margins. This accounts for nonlocal pressure across cutoff and curl inverse, not simply ignoring boundary pressure.

Choose finite L sufficiently large that actual p′_Euler,L remains small positive (as close as desired to selected periodic value), actual Crr_num_L/Z_L positive bounded away from zero. Then freeze this one actual compact smooth u0. All subsequent local evolution is full R³ NS/Euler. There is no need to identify finite-volume periodic evolution with R³. Standard H^m local smooth existence on uniform short interval for nu in [0,nu0] follows from incompressible energy estimate at m large, viscosity nonnegative; all needed finitely many time derivatives uniformly bounded by taking higher initial smooth norms. No any future Sobolev assumption.

## 3. Actual matched entropy and arbitrarily small geometric-square coefficient

For this compact even initial field, rho=|ω0|²/Z0 and b_epsilon=log(1+rho/epsilon). As epsilon->0,
B=log(1/epsilon)+int rho log(rho+epsilon), C0∈[0,1], Be=B−C0.
Since rho bounded compact and int rho=1, int rho |log(rho+epsilon)| uniformly finite (rho log rho at zero), Be~log(1/epsilon), and the actual matched normalized density
rho(b_epsilon−C0)/Be ->rho in L¹ and L². Thus true C_epsilon=−int(b_epsilon−C0)ω0·H1_L ω0/(Z0 Be) tends actual Crr_num_L/Z_L>0; no absolute clipping on pressure.

At Euler t0, raw x=K/Be=Cp/Be=0. Moreover x′=Cp′/Be ->0 as epsilon->0. To check explicitly, Cp=∫b j−pB, j=ω·q/Z, p=∫j, p(0)=0. Thus
Cp′=∫log(rho+epsilon) j_t−p′∫rho log(rho+epsilon)+∫rho_t j/(rho+epsilon).
The common log(1/epsilon) cancels EXACTLY. At t0 j_t has compact support and |j_t|<=C|ω0| by smooth q_t and q<=C|ω0|; both omega_t,q_t actual material/physical derivatives with full pressure; q_t bounded. Therefore first term uniformly integrable (|ω| log |ω|² bounded at zero). Last term uniformly integrable since |j|<=C rho and rho_t smooth compact at initial time from vorticity equation. Hence Cp′ bounded uniformly in epsilon, proving limit. This exact centering prevents the large log normalization from falsely enhancing the geometric response.

For any requested M>0, choose alpha sufficiently close below endpoint and finite L so p′ small enough in base units relative to actual uniform positive Crr coefficient. Choose epsilon sufficiently small so |x′| small enough too. Then Euler initial coefficient
Dgeo(t)/t² -> (p′+x′)²+x′²
can be made smaller than Crr/(100M), while positive regenerated pressure coefficient essentially Crr. Unlike parity alone, this uses the exact four-mode quartic cancellation tune, with no arbitrary scalar stress. The viscosity x_nu(0)=O(nu) at fixed epsilon (all gradient stores finite); x_nu′(0)->x′_Euler and p_nu′(0)->p′_Euler uniformly as nu->0 by full short-time smooth local theory. Thus on times t small with nu/t sufficiently small same quadratic coefficient separation persists.

## 4. Genuine high spatial density and high pressure Fourier output, even fixed numerical epsilon

The pressure gate classifies rho>a0 Z with fixed a0>0 and full low output cutoff K(t)=C_K c(t)^(2/5) (up to its fixed units) c=Z/U. Use standard exact NS scaling u_b(x,t)=b u(bx,b²t), same viscosity; passive split scales too by uniqueness of the passive equation. Then U_b=b^-1U,Z_b=bZ, rho_b=b³rho,c_b=b²c, H_rr,b=b⁴ H_rr. Actual high density mask corresponds to rho>a0 b^-2 Z; actual output low cutoff relative to reference wave numbers is K_b/b=b^(-1/5)K. Thus scale large b makes both actual gates high independently of future data.

This can be done at ANY fixed numerical physical epsilon_phys>0: base evaluation uses epsilon=epsilon_phys/b³, so B,C0,Be and matched density normalization transform exactly. Choose finite b large AFTER freezing compact u0 and BEFORE selecting physical time interval and nu. The base epsilon->0 asymptotics above guarantee x′ and matched pressure convergence. At initial time, low projection P_{b^(-1/5)K(0)} H1_L ->0 in L² by Fourier dominated convergence (bounded smooth cutoff, no positive minimum wave number assumed). Weighted rho(b−C0)/Be converges in L², and low-density excluded weight tends0 (bounded rho, compact support, rho=0 on excluded limit). Thus true initial coefficient of high-density/high-output H1 tends Crr_num_L/Z_L>0. Choose b avoiding any positive-measure initial density threshold level; at most countably many positive level values have positive measure. Then the actual source mask converges as t->0 along the smooth fixed-scale history by dominated convergence (uniform along nu->0 short intervals with local smooth convergence). For fixed epsilon and b all other derivatives finite. This order of choices avoids assuming estimates uniform as epsilon->0 on a later interval.

When projecting pressure before computing its temporal source, retain actual derivative of cutoff. If H_high=(1-P_{K(t)})H_rr, then ∂t H_high=(1-P_K)∂t H_rr−∂t P_K H_rr, with ∂t P_K=(K′/K) times smooth supported derivative multiplier. Actual K′/K is bounded on this fixed short interval since c>0 smooth. The material transport term includes full [u·∇,P_K] if separated; no commutator dropped. At the t-order evaluated below these actual terms are O(t²) because H_rr=O(t²). In the source expression one may integrate physical spatial mask without differentiating masked storage; if instead defining masked endpoint stock, actual moving-boundary terms are needed and NOT certified here. We only claim high source obstruction.

Raw units scale as p,x~b², Dgeo and zraw~b⁴, raw J_e~b⁶, so normalized z=zraw/(2nu²c²), J_e=Jraw/(4nu³c³) and normalized Dgeo/(2nu²c²) are invariant under this standard scaling. The comparisons below can be made in reference units and then transferred exactly to selected physical units. Each selected datum has one fixed positive viscosity; varying nu or b across families does not refute data-dependent constants.

## 5. True regenerated temporal jet and complete linear pressure-piece material jerk

Actual passive ω_o(0)=ω0, (∂t+u·∇−nuΔ)ω_o=0; ω_r(0)=0 and its exact difference PDE has source q=Sω. Therefore actual ω_r=t q0+O(t²) in high H^m at t0, uniform nu small on fixed short interval, and ∇u_r=t∇v1+O(t²) by order-zero reconstruction. Its actual H_rr=t² H1+O(t³), ∂tH_rr=2t H1+O(t²) by quadratic source and CZ. Pressure projection with time-dependent cutoff has same leading coefficients H1_high fixed at initial cutoff, actual cutoff derivative O(t²) as above. This is true new regenerative source, absent at initial state.

Use complete linear pressure-piece jerk from α_physical (full H can be replaced linearly by this piece, not clipped separately):
z_p=−ω·Hω/Z, P0=∫z_p, d_p=z_p−P0 rho, P_W=∫(b−B)z_p.
Lcal=D_t−nuΔ,
Pcal_H=−ω·(Lcal H)ω/Z−2q·Hω/Z
+2nu sum_l ∂lω·H∂lω/Z+4nu sum_l ∂lω·(∂lH)ω/Z.
Then raw entropy jerk J_e(H)=∫[(b−C0)/Be] Pcal_H
+[2∫g d_p/(rho+epsilon)+nu∫d_p|∇vlog|²−2nu∫∇vlog·∇d_p−nu P0 I_F]/Be.
Here g actual signed normalized density production, vlog=log(rho+epsilon), I_F=∫|∇rho|²/(rho+epsilon). All pressure terms kept jointly, actual global P0 and d_p not redefined when selecting a spatial source mask (replace scalar I_F term by its physical integrand for such pointwise bookkeeping). For H=H_rr, or its genuine time-varying high output piece, H=O(t²), spatial derivatives O(t²), actual ∂tH=2t H1_high+O(t²). Thus Lcal H=2t H1_high+O(t²) with full transport, diffusion and cutoff derivative included; all other displayed Pcal_H terms O(t²). All d_p/P0 terms O(t²) at fixed epsilon (g actual bounded). Hence using actual same high density source mask,
zraw_rr,high(t)=t²(C_high+o(1)),
Jraw_e,rr,high(t)=2t(C_high+o(1)),
with same initial positive matched integral C_high. Uniform o(1) as t->0,nu->0 at fixed selected datum,epsilon and scaling; mask threshold non-atomic chosen above. This is pressure temporal production, not replacing full J_e with derivative of a clipped scalar z+. Other pressure pieces may cancel in the full signed jerk; they have not been estimated or charged away.

Choose base δ>0 sufficiently small, and ONE fixed positive nu with nu/δ sufficiently small. Then on actual full history t∈[δ,2δ]:
zraw_rr,high>0, raw J_e,rr,high>0, zraw_rr,high≥M Dgeo.
Also normalized J_e,rr,high/[Dgeo/(2nu²c²)] can exceed any fixed positive factor (raw jerk divided by 2nu c Dgeo, scaling invariant). This is not a dimensionally incorrect comparison of a physical rate-cubed with a physical rate-square. It tests actual fresh self source and actual full material derivative contribution, not their unsigned norm envelopes. No assertion whole D_J or full signed right of J has a particular sign; jerk includes other physical pressures and covariance sources that may cancel.

Finally these are true growing product records from the original initial state, not just local positive stretching. At t0 p=0 exactly; p′_Euler>0 small but fixed. Actual p(t)=p′_Euler t+O(t²+nu t) on chosen short interval, and m=A/Z,c positive smooth bounded. d(log UZ)/dt=2[p−nu(m+c)], with time derivative positive for sufficiently small t,nu since p′ bounded below and ν(m′+c′) small. Thus log UZ convex initially, starts declining (nu>0), then rises; and log(UZ(t)/(U0Z0))=p′_Euler t²+O(t³+nu t)>0 for t>=δ by sufficiently small fixed nu/δ. All t∈[δ,2δ] exceed initial product and every earlier value, and chi=(p−nu m)/(nu c)>1 there. Standard scaling preserves this exact record comparison. No reset at δ.

## Conclusion

Actual smooth finite-energy NS fields exist with zero regenerated pressure at initial time, then positive freshly generated pressure self contraction and positive material temporal jerk in the genuine high-density/high-output complement, simultaneously arbitrarily large compared to the raw geometric quadratic response (with dimensionless jerk comparison as specified). At positive times these are true growing product records. Each witness is one fixed ν>0 history, on genuine finite short windows. Parameter alpha, cutoff size, scaling and ν are selected across the stress family; their initial high norm/time costs remain data-dependent. This does not produce arbitrary-length divergence on one fixed datum or refute a data-dependent cumulative signed estimate. It disproves a universal local dominance mechanism of those quadratic terms over each regenerated pressure or jerk component. The full signed combined nonlinear ledger, later self-regeneration and one fixed-history uniform bound remain OPEN; no new J_E/A,¾D3, no double debit.