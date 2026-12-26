# Weighted geometric bridge: logarithmic speed clock, full velocity-polarized Hessian and exact coupled viscosity

25 December 2026. **Three precise closed results:** (i) energy-only logarithmic cumulative velocity amplitude on a single smooth trajectory, (ii) actual speed-weighted, log-loss potential and signed cumulative second/third geometric balances, (iii) a globally nonnegative velocity-polarized pair stock that cancels the ENTIRE signed near pressure kernel, with a genuine common coercive square including the inherited memory gradient. The remaining strong weighted pressure/curvature/record source is NOT proved bounded, and the historical small-separation log loss is not automatically the enstrophy-record log. Global regularity remains open. Continues FULL-LOGARITHMIC-MEMORY-POTENTIAL-BRIDGE.md and prior coupled notes. All results are on one sufficiently smooth unforced solenoidal R³ NS trajectory, with E=||u||₂²/2, Z=||ω||₂², E'=-νZ, ν>0. Constants can depend on u0,ν and a finite time upper bound T. No assumed global bounded velocity, D3 integrability, monotone records or compulsory turning.

## 1. Energy-only bound of the time-integrated speed with global record logarithm

Use M_Z(t)=max_{s<=t} Z(s), Z0>0, L(t)=log(M_Z/Z0). Distinguish M_Z from the closest-distance pair memory M below. If Z0=0 the finite-energy solenoidal initial field is zero, a separate trivial case. Let A2=||Δu||₂². Derive the required weighted palinstrophy debit directly: P=∫ω·Sω <=||S||₃||ω||₃² <= C Z^(3/4) A2^(3/4) by interpolation H¹ and solenoidality. Young and H=P−νA2=Z'/2 give
Z'+ν A2<=Cν^-3 Z³.
Divide by M_Z²; integration by parts of the signed Z' term gives ∫ Z'/M_Z² >=−1/Z0 (the derivative of M_Z contributes a nonnegative term). Thus
P0 := ∫_0^T A2/M_Z² <= 1/(ν Z0)+C E0/ν^5.
This is the same known weighted palinstrophy debit, not an additional energy reservoir.

Choose fixed k0>0, smooth dyadic frequency decomposition with shell radii k_j=2^j k0 for j>=0 above the fixed low band. Use exact projected mild equation u_t−νΔu=Leray(u×ω); the nonlinear source before projection obeys ||u×ω||_{3/2}<=||u||_6||ω||₂<=C Z. For an annular smooth Fourier multiplier at radius k_j the kernel estimates are
||e^{ντΔ} P_j v||∞ <= C k_j^(3/2)e^{-cν k_j²τ}||v||₂,
||e^{ντΔ} P_j Leray f||∞ <= C k_j² e^{-cν k_j²τ}||f||_{3/2}.
For the second, rescale to unit annulus, differentiate the smooth compactly supported multiplier finitely many times (polynomial τ factors absorbed into the exponential), integrate by parts for spatial kernel decay, and apply Young with kernel L³ norm; first follows by Fourier Cauchy. Constants uniform in j and τ>=0. Integrating the Duhamel formula over [0,T] and over its actual source times (no artificial reset) yields
∫_0^T ||P_j u||∞ <= C/(ν sqrt(k_j)) ||u0||₂ + C/ν ∫_0^T Z.
These are estimates of an AUXILIARY speed norm, not a replacement of signed transfer in the geometric ledger. Initial terms sum geometrically over j. The fixed low band contributes <= C k0^(3/2) T sqrt(E0).

Choose upper K=k0 (M_Z(T)/Z0)^2, rounded to the adjacent dyadic threshold. The number of middle shells is at most C+2L(T)/log 2. At frequencies |k|>=K (with a constant adjustment for overlapping masks), Fourier Cauchy gives
||u_{>K}||∞<=C K^-1/2 ||Δu||₂,
∫_0^T ||u_{>K}||∞<=C K^-1/2 M_Z(T) sqrt(T P0)<=C k0^-1/2 Z0 sqrt(T P0).
Consequently on ANY existing finite smooth strip,
**S(T):=∫_0^T ||u(t)||∞ dt <= C[k0^(3/2) T sqrt(E0)+ k0^-1/2 sqrt(E0)/ν + k0^-1/2 Z0 sqrt(T P0) +(E0/ν²)(1+L(T))] <= C(u0,ν,T,k0)(1+L(T)).**
No pointwise velocity supremum up to a putative singularity was assumed, no analytic tail estimate needed. This is a self-contained logarithmic speed estimate; no claim about priority in the existing literature. The same energy and weighted palinstrophy terms can cover multiple RHS coefficients, not independent budgets.

## 2. Actual pair logarithm and global record: two rigorously controlled deformation parts

For actual material pair y=x−x', rho=|y|, n=y/rho, d=U−V, q=n·d, let s(t)=min_{0<=r<=t}rho(r)>0. Pair memory M=s^-3, beta=M rho³−1, a=log(1+beta). If tau(t) is a true earlier minimizing time, exactly a(t)=3∫_{tau(t)}^t q/rho dr along the same history. Choose the smooth instantaneous low velocity cutoff K_l(t)=k0 (Z(t)/Z0)^(1/3)(1+L(t))^(2/3). Bernstein and finite enstrophy give ||∇u_low||∞<=C K_l^(3/2)sqrt(Z)=C k0^(3/2)Z(1+L)/sqrt(Z0). Since q_low/rho is the longitudinal segment mean of this actual deformation, its total absolute contribution over ANY subset of history obeys
∫ |q_low|/rho dt <= C k0^(3/2) E0/(ν sqrt(Z0))(1+L(T)).
There is no differentiating a moving cutoff in this first-order splitting. If it is differentiated in a further identity its derivative must be included. Furthermore on every portion of history with rho>=r0>0,
∫ |q|/rho dt <=2 S(T)/r0<=C_{r0}(1+L(T)).
These are actual exact logarithmic-record controls for low-frequency deformation and macroscopic excursions, independent of how often the pair reenters. Signed high-frequency deformation while the distance is small remains; one cannot infer ell_R(s)=1+log(R/s)<=C(1+L) on arbitrary tiny material pairs. No equivalence of the two logarithms is assumed or claimed. The speed estimate also gives additive displacement bounds for any material points, not a universal bound on their inverse separation.

## 3. Full SPEED-WEIGHTED potential with the previously proved squared-log historical loss

Retain previous U_p=M rho²/2+rho^-1−(3/2)M^(1/3)>=0 (notation U_p avoids confusion with endpoint velocity U). K=∇_y² U_p=3rho^-3 A, Bp=M−rho^-3, T_p=∇_y³U_p. Let λ_R=ell_R(s)^-2 on s<=R, V_R=λ_R U_p. The proved critical power-memory ledger gives ∫∫_{rho<=R} V_R <=6R² t C_f E0/ν, with C_f independent of radius; recall its proof from f_R=rho^-3/2/(1+log(R/rho)), b_f=max f_R−f_R and the exact reflection, without speed or D3. It includes genuine strong exponential memory. Take chi=chi(rho,t) nonnegative smooth radial cutoff supported rho<=R and w=(|U|+|V|)/2. **Do not assume w bounded uniformly in time.** Use w<=||u(t)||∞ only after the actual paired power estimate. Section 1 now provides
∫_0^T∫∫ chi w V_R <=6 R² C_f T E0/ν S(T) <= C R²(1+L(T)).
This closes the actual speed-weighted potential exposure (whereas the previous note did not bound it). Sum over dyadic annuli R_j=2^-j R0 with exact cutoff partitions of unity and the same original history M: ∑R_j²=(4/3)R0², so the ENTIRE weighted potential distribution is summable on all these scales, independent of the number of active scales and visits. This uses the same energy clock once with its summed coefficient.

Set W=chi w, F=δA_u=−δ∇p+νδΔu, J=D₂ F. Retain all original material identities:
D U_p=Bp rho q,
D²U_p=K[d,d]+Bp y·F+(D M)rho q,
D³U_p=T_p[d,d,d]+3K[d,F]+Bp y·J+(D M)(|d|²+y·F)+D[(D M)rho q].
Here D=D₂. As proved, D^j V_R=λ_R D^j U_p for j=1,2,3 in the distributional time sense (the last weighted reflection derivative is interpreted by product rule). No missing switch term should be suppressed. The full SPEED-WEIGHTED second and third sources are
G2=W D² V_R+2(D W)D V_R+(D² W)V_R,
G3=W D³ V_R+3(D W)D² V_R+3(D² W)D V_R+(D³ W)V_R.
These include mean-speed/relative acceleration, pressure, viscosity, orientation, memory and moving-window terms. The derivatives of W are EXACTLY the whole product-rule terms, not separated absolute bounds. For any compact smooth time test η in (0,T), integrate along the same pair labels:
∫ η G2=∫ η'' W V_R, ∫ η G3=−∫ η''' W V_R.
Consequently BOTH entire signed integrals have absolute upper bound C R²(1+L(T))||η^(j)||∞ for j=2,3. This is a genuine unconditional cumulative estimate of the full velocity-weighted combined material balance **at the displayed pair logarithmic loss**. It allows arbitrary reactivations; time test boundary cost retained, no eventual discharge assumption. Sum dyadic annuli with the same ∑R_j² bound. It is not a bound of each pressure/jerk/mean-speed term or of their positive variations, and does not imply the original unweighted J_r estimate. It is a distributional time-test result, not a claimed uniform endpoint bound.

The actual original critical near pressure kernel has a mean-speed and a speed-mismatch term with their own exact ratios. The third derivative above groups K[d,F] and (D w)K[d,d] with coefficients 3 and 3, not the original 2 and 1 in the time derivative of wK[d,d]. One cannot silently identify these. The next section supplies a separate exact cancellation of their full cubic kernel before any inequality.

## 4. A globally nonnegative velocity-polarized stock that cancels the ENTIRE near pressure kernel

Use the true critical field h(u)=|u|u, H=δh=h(U)−h(V), delta_r=|U|−|V|, m=(U+V)/2, w=(|U|+|V|)/2. Thus H=w d+delta_r m exactly, m·d=w delta_r, ||m||<=w. For d!=0 and w>0 let x=delta_r²/|d|² in [0,1]. Then
H·d=w|d|²(1+x), |H|²<=w²|d|²(1+3x).
For any unit n, 2(n·H)(n·d)>=H·d−|H||d| (use the reflection matrix 2nn^T−I of norm one). The exact inequality sqrt(1+3x)−1−x<=1/12 follows by squaring x+13/12, difference (x−5/12)². Hence the signed radial cross term satisfies
(n·H)(n·d)>=−w|d|²/24.
This derives the needed isotropic memory coefficient; it is not fitted to simulations.

Keep actual K=3rho^-3 A=Bp I+3rho^-3 nn^T and add a single isotropic positive memory component: Ktilde=K+κ M I, with κ=1/4 (twice the sufficient coercivity threshold 1/8; explicit margin). For all beta>=0,
H^T Ktilde d>=rho^-3 w|d|²[(1/8)+(5/4)beta]>=0.
Indeed use H·d>=w|d|², radial lower bound, and M=rho^-3(1+beta). This is derived from the actual endpoints, no bound on speed or comparability of U,V. The stock
**F_star=(c/3)∫∫chi H^T Ktilde d>=0**, c=3/(8π),
is an alternative to F_geo+F_sep, NOT an additional copy of the old stock/debit. It retains original A in K, adding explicitly the constant-in-y memory Hessian κMI (the Hessian of κM rho²/2 at fixed history). Its derivative at new records MUST be charged; it is not free. The potential base U_p and its reflection remain exactly as in section 3; only this new cross stock is used in the alternative critical pressure balance. On compact smooth strips F_star is finite by the earlier increments bound |H|<=2w|d| and w|d|²<=(3/2)|δg|² with g=√(2/3)|u|^1/2u. Finiteness near the diagonal follows from the same translation estimate; no uniform blowup bound asserted.

The already justified R³ pressure-pair identity has
W_near=−(c/3)∫∫chi T_p[H,d,d].
Because the added κMI is independent of y at fixed history, D Ktilde=T_p[d]+(1+κ)(D M)I. Differentiate the full stock BEFORE splitting velocity or pressure:
D(H^T Ktilde d)=T_p[H,d,d]+(1+κ)(D M)H·d+(D H)^TKtilde d+H^TKtilde F.
The cubic term cancels W_near **including the speed-mismatch contribution** (not just w times d). This is exact even with beta arbitrary and through all reflections. Thus with Y=∫|u|³/3, D3 the actual critical dissipation, there is the alternative exact ledger
(Y+F_star)' +D3 = W_far+ B_cut +R_star+P_star+V_star,
B_cut=(c/3)∫∫(D chi) H^TKtilde d,
R_star=(c/3)(1+κ)∫∫chi (D M) H·d >=0,
P_star=−(c/3)∫∫chi [(δ(Dh(u)∇p))^T Ktilde d+ H^T Ktilde δ∇p],
with V_star below. The pressure projection is still the actual pressure of u. No |pressure| or imposed negative sign. R_star<=2(1+κ)R_comp=(5/2)R_comp by H·d<=2w|d|². The preceding closed record sector w|d|²/|q|<=kappa(t,rho), ∫ kappa<=K0, now has R_star,B<=K0 Z/4, using the SAME original debit replacing (not adding to) R_comp,B; the strong outside sector is not closed. Any log-weighted version of the stock cancels only the correspondingly weighted near pressure kernel and contributes its exact moving-weight derivative. The unweighted ledger above has no λ and does cancel the actual whole near kernel.

## 5. Joint remaining viscosity square without treating speed derivatives separately

Let d_j=∂X_j d, m_j=∂X_j m, for X=(x+x')/2. Define endpoint Jacobians D h(U)=r I+r xi_U xi_U^T and D h(V)=s_speed I+s_speed xi_V xi_V^T (xi=unit velocity, Dh(0)=0). Put P_h=(D h(U)+D h(V))/2, C_h=D h(U)−D h(V). Then H_j=∂X_j H=P_h d_j+C_h m_j exactly, P_h=w I+R_h with 0<=R_h<=w I. Let Q_h(u)=∑D² h(u)[∂j u,∂j u], with D²h[v,v]=2(xi·v)v+(|v|²−(xi·v)²)xi off zero. Use h_eps=sqrt(|u|²+eps²)u and pass on smooth strips; second derivatives are bounded by C and the chain rule holds a.e. at zero. From D h Δu=Δ h−Q_h and common-translation integration by parts,
V_star=−(cν/3)∫∫chi [∑G_j+ (δQ_h)^T Ktilde d],
G_j=2 d_j^T Ktilde H_j+(1+κ)(∂X_j M)(H_j·d+H·d_j).
Here δQ_h is the endpoint difference; memory spatial gradient retained, not treated as passive constant.

S_h=(Ktilde P_h+P_h Ktilde)/2 is strictly positive when w>0. Proof: Ktilde condition number <=13 (radial vs transverse eigenvalues, largest ratio at beta=0 with κ=1/4). For any x, the elementary spectral inequality ||Ktilde x||||x||/(x·Ktilde x) <=(13+1)/(2sqrt13)=7/sqrt13<2 follows from Ktilde²−(kmax+kmin)Ktilde+kmax kmin I<=0 and completing the resulting square in x·Ktilde x. Also (2R_h/w−I) has norm<=1, hence
x^TS_hx >= (w/2)[3 x·Ktilde x−|Ktilde x||x|] >= (w/2)x·Ktilde x.
This is a non-empirical coercivity of the combined velocity Jacobian and augmented Hessian; even wildly unequal endpoint speeds are allowed.

Let M_j=∂X_j M, b_j=Ktilde C_h m_j+[(1+κ) M_j/2](P_h d+H).
Then the precise whole common viscosity expression completes as
G_j=2(d_j+(1/2)S_h^-1 b_j)^T S_h(d_j+(1/2)S_h^-1 b_j)
       −(1/2)b_j^T S_h^-1 b_j +(1+κ) M_j d·C_h m_j.
The last two are retained signed corrections, as is δQ_h. This keeps the true memory-gradient and mean-speed cross terms together; the negative square is not counted again in the earlier wK square. It is an alternative full allocation of the same viscosity, not an extra negative physical dissipation. At w=0 all velocities are zero; use the regularized undivided chain rule, no arbitrary inversion. This inverse and the curvature belong to the same actual endpoint velocities.

On the strong beta>=1 subset with |d|<=K_r rho^gamma, gamma>0, F_star weighted by λ_R has a further genuine exposure bound without assuming w|d|² bounded: since Ktilde<= (3+κ)M I and |H|<=2w|d|, the density is <=C K_r² R^(2gamma) w M/ell_R(s)². The proven critical power-memory estimate and section 1 give time integral <= C K_r² R^(2gamma) T E0/ν S(T), summable across dyadic annuli. This is optional nonoverlapping stock exposure only, not a bound of the unweighted source or a claim that the relative increment condition holds globally.

## 6. Status / scope

Closed: actual cumulative speed logarithm from energy plus the proven weighted palinstrophy debit, two explicit controlled contributions to actual log pair deformation, speed-weighted full A potential including complete second/third product terms with the historical squared-log loss, globally nonnegative polarized storage and exact cancellation of the **whole** near pressure kernel, and its own complete common viscosity square with explicit coercivity. All exact identities preserve arbitrary reactivations, reflection, cutoff and the one physical kinetic-energy budget. No extra D3 finiteness is assumed. The first log concerns global enstrophy records; the remaining pair loss concerns the actual history of very small material separations. Controlling the remaining high-frequency microscopic signed deformation and the strong unweighted pressure/memory/curvature source of the new ledger is not yet established. In particular neither the signed compact-time test bound nor the full cubic cancellation proves an energy-only bound of that remaining source or of J_r. Global regularity stays OPEN, not renamed. Companion JS checks 512 exact rational paired cases for positivity, coercivity and the complete mixed viscosity square; proof is the algebra above.
