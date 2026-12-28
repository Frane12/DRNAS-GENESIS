# Original pressure-memory remainder: same-tensor fresh contraction, exact anchor telescope, and numerical common object
28 Dec 2026. **PROVED unconditional fixed-old pressure-donor reduction; conditional summable three-slot fresh reduction with explicit anchor errors; no small-o upper proved.** CORE independently checked the pressure split, signed scalar entropy coupling, threshold error, scale exponents, and memory terms. NEMESIS reconstructed the accepted 45 raw Fourier fields in the accompanying separate audit. No new evolution, no double accounting, 3/4 D3 untouched.

## 1. Exactly the same functional, not a new independent budget
Retain the original U,Z,A,L=-Delta, true record M=max Z, h=h0(M/Z0)^(1/4), w=(1+log(M/Z0))^-1, q_h(u)=(|u|-h)_+^2 u/|u|, S_h=integral (|u|-h)_+^3/3, J_h=integral (|u|-h)_+^2, D_h=nu integral grad u : Dq_h(u) grad u, P_h=-<grad p,q_h>. The value at zero is defined continuously.
  d(w S_h)+w D_h dt+dB_mem=w P_h dt,
  dB_mem=[w^2 S_h+wh J_h/4] dlog M.
All terms are full actual field and Stieltjes memory. The disjoint pressure partition already in 8a1c8e has P_h=P_paid+P_remaining, with int w|P_paid| finite on the stated complete-prefix setting. Define the common observable
  Rsharp_N=int_0^(b_N) w P_h dt-B_mem([0,b_N]).
Then the ORIGINAL target R_N=Rsharp_N-int w P_paid. In R^3 their difference is uniformly bounded in that setting. For fixed p=7/8 the target scale Q_N=M_N^(1/4)/(1+N) is comparable to 2^(N/4)/(1+N) times data. Thus R_N=o(Q_N) iff Rsharp_N=o(Q_N). A bounded paid perturbation is harmless; no paid sector is reopened or spent twice. This is a true mathematical equivalence of the requested asymptotic upper objective, not a claim that the two finite-prefix numbers coincide.

Rsharp is the same formula we can evaluate on either R^3 or a periodic domain, using the specified spatial measure consistently for all inner products and coefficients. Numerical finite-grid fields are NOT R^3 continuum solutions. The NEMESIS shared observable on the accepted periodic path is exactly Rsharp (physical pressure, actual threshold/weight/record and correction below), not the simpler earlier HH-high diagnostic.

For an exact native solenoidal Galerkin ODE, let e_G=<N_native-N_full,q_h> denote the signed truncation correction (zero for true untruncated NS). The exact common ledger is
  Rsharp_N=[w S_h]_0^(b_N)+int w D_h-int w e_G.
Equivalently the native corrected pressure source is P_h+e_G. In a discrete time integrator any separate time-consistency/ quadrature error must also be retained. Do not equate spatial partition agreement with an exact time integral. In R^3 e_G=0. The numerical source quadrature and the endpoint-plus-D_h reconstruction are independent routes to THIS SAME formula. See the accompanying diagnostic data; 15-node time quadrature is explicitly not certified. The later R^3 far-kernel partition does not yet have a single frozen periodic numerical adaptation; inventing it after the fact to force P_remaining agreement is prohibited.

## 2. Full tensor and causal pressure contraction: arbitrary scales
Set T=u tensor u, D=-div T, N=Pi D=u_t+nu Lu, g=(I-Pi)D=grad p. All are the actual equation. The raw advective contraction <D,q_h(u)>=0 (integrated divergence of the radial entropy); hence P_h=<N,q_h(u)> exactly. Do not separately impose this zero for a donor subset of T.

Fix ANY earlier smooth anchor a and v(t)=H_(t-a)u(a), H_t=exp(-nu Lt), r(t)=u(t)-v(t)=int_a^t H_(t-s)Pi D(s) ds. All are solenoidal. No physical restart.
The pressure of the true stress T is the pressure of r tensor r plus old-containing tensors v tensor v, v tensor r, r tensor v. Define the pressure linear map g[T]=-(I-Pi)div T. Mixed Poisson symmetry, for solenoidal v,r, gives div[(v.grad)r]=div[(r.grad)v]. Therefore the old/mixed pressure-gradient L2 norm can be estimated with the derivative ON v:
  ||g[T]-g[r tensor r]||_2 <= C ||grad v||_infty (||v||_2+2||r||_2).
On t>=a+delta0 for any fixed delta0>0 the old heat gradient is bounded by the fixed anchor energy and elapsed heat smoothing; no higher initial norm assumption needed there. For the actual full q_h(u), ||q_h(u)||_2<=||u||_4^2<=C U^1/4 Z^3/4, integrable over finite T from the ordinary kinetic budget. Thus old-containing PRESSURE-DONOR action paired against the actual q_h(u), integrated with w, is absolutely finite on arbitrary later (including nonconforming) scales. Earlier fixed smooth prefix finite. This doesn't automatically pay q_h(u)-q_h(r) on arbitrary scales.

On a hypothetical divergent record history the threshold h eventually exceeds bounded ||v||_infty, so q_h(v)=0. The exact MVT expansion is
  q_h(u)=q_h(v)+Hbar_h(t) r,
  Hbar_h(t)=int_0^1 Dq_h(v+theta r) dtheta.
Hbar is actual spatially varying symmetric PSD Hessian average; h is the original actual record-based threshold. Write G(t,s)=H_(t-s) Pi D(s). Then, modulo an absolutely finite old pressure-donor action and the already finite paid original pressure sectors, the pressure portion of R_N is exactly
  -int_{t} w(t) int_a^t int_a^t int_a^t
     <g[G(t,s1) tensor G(t,s2)], Hbar_h(t) G(t,s3)> ds1 ds2 ds3 dt,
with the SAME actual B_mem subtracted. All three Duhamel slots originate in the single actual T history. This is exact multilinearity, not a new independent force or a presumed loss of phase. Each G is solenoidal and the pressure g in this formula is the full gradient. Thus only the projection-Hessian commutator survives:
  <g12,Hbar G3> = <g12,[(I-Pi),Hbar]G3>.
For a spatially constant scalar Hessian it vanishes; actual anisotropy and spatial variation need not vanish or have a fixed sign. Do NOT apply this orthogonality identity to a physically truncated pressure kernel component that is not itself guaranteed a gradient. Instead use the full pressure and subtract the previously paid finite action once, as in section 1.

## 3. Stronger all-slot fresh reduction on actual fast scale-conforming stages
Assume on a given stage j the ACTUAL gates K_j~M_j^(2p-1), Delta_j~M_j^(1-3p), Amax_j<=C M_j K_j^2, for fixed p>3/4 (or uniform p_j in [p_min,1] with p_min>3/4). Do not deduce these from P alone. Earlier anchor stages themselves need NOT meet these gates. Use i_j=floor(eta j) for fixed 0<eta<min(3p_min-9/4,2p_min-3/2,1/4); the earlier general cubic record barrier A(a_i)<=CM_i^3 gives
  V_i:=||H u(a_i)||_infty <= C M_i <= C M_j^eta,  ||grad H u(a_i)||_2<=sqrt(M_i).
All time-dependent old and fresh fields below are restriction of true Duhamel from this anchor a_i. In current stage u∞<=C M_j^p and grad u norm<=C sqrt M_j. The fresh r=u-v satisfies same bounds up to constants and ||r||_2<=2sqrt(U0).

By mixed Poisson symmetry NOW place derivative on fresh/current r:
  ||g[T]-g[r tensor r]||_2 <= C V_i sqrt M_j.
And Lipschitz Hessian bound |q_h(u)-q_h(r)|<=C(|u|+|r|)|v| gives
  ||q_h(u)-q_h(r)||_2<=C V_i sqrt U0,
  ||g[r tensor r]||_2<=C M_j^(p+1/2).
Thus actual integrated old pressure donor and test errors obey respectively
  C w_j Delta_j V_i M_j^(5/4) <= C w_j M_j^(eta+9/4-3p),
  C w_j Delta_j V_i M_j^(p+1/2) <= C w_j M_j^(eta+3/2-2p).
Our eta makes both geometric summable, even over a gated subsequence and even when earlier anchor stages are ungated. For p=7/8 choose eta=1/5: exponents -7/40 and -1/20. The growing window length is j-i~.8j, NOT fixed h. The old errors are assigned ONLY to the disjoint current integration stages. No double expenditure of overlapping Duhamel histories. The fixed anchor route of section 2 applies to the nonconforming complement but does not pay its test difference. At p_j->1 the same inequalities still pay these old pressure errors when actual uniform scale gates hold; epsilon_j=nu K_j^2 Delta_j need not vanish and no Euler limit is presumed.

Therefore on the full fixed p=7/8 late gated chain, the ORIGINAL R_N equals
  sum_j int_(I_j) w P_h[r_j] dt - B_mem + O(1),
where P_h[r_j]=-<g[r_j tensor r_j],q_h(r_j)> and each r_j uses the true Duhamel from i_j, not an independent NS history. B_mem is still the actual memory of u. On mixed gated/ungated sequences use this reduction only on gated stages, plus section 2 on the complement.

Write q_h(r)=beta_h(|r|)r with beta_h(s)=(s-h)_+^2/s. The fresh pressure is EXACTLY
  -int_(I_j) w(t) int_(a_i)^t int_(a_i)^t int_(a_i)^t
      <g[G(t,s1) tensor G(t,s2)], beta_h(|r(t)|) G(t,s3)> ds1 ds2 ds3 dt.
Or integrate spatially by parts to get the signed pressure potential of the first two slots paired with G3 dot grad beta_h(|r|). Here grad beta=(1-h^2/s^2) grad s on s>h, zero otherwise. A spatially constant beta term cancels, but the actual phase/direction and speed gradient are not constant. No q_h approximation entered. Pressure and the prior three fresh Fourier phases are drawn from exactly the same T and elapsed windows. This is the intended pressure-Duhamel coupling. It is not a claimed antisymmetric cancellation among unequal creation times.

## 4. Threshold neutrality on the same ledger
For any actual solenoidal v (including r_j, even though it is not an autonomous NS solution), pressure neutrality <g[v tensor v],v>=0 gives
  q_h(v)-q_0(v)+2h v = a_h(v), |a_h(v)|<=C min(h|v|,h^2).
Thus ||a_h(v)||_3^3<=C h^4||v||_2^2, and ||g[v tensor v]||_(3/2)<=C||grad v||_2^2. The signed pressure difference is bounded by C h^(4/3) ||v||_2^(2/3)||grad v||_2^2. On the gated stage of section 3 its weighted integrated cost is <=C w_j M_j^(7/3-3p), summable for fixed p>7/9, including 7/8 and uniformly near 1 under the gates. For all p>3/4 the cost is lower order than the necessary w_j M_j^(2-2p) target on a full fixed-p gated chain. On ungated stages no global bound on int w h^(4/3) Z assumed. In particular for p=7/8 the original R_N reduces modulo O(1) to the UNTRUNCATED fresh cubic pressure plus the **original** negative B_mem. Do not substitute an untruncated storage or erase record memory simply because this pressure error is finite.

## 5. Exact fresh entropy telescope with changing anchor, no hidden reset
For the fixed p=7/8 chain, one can go further using the TRUNCATED q_h on r_j. Let N(r)=-Pi[(r.grad)r]. The exact fresh equation r_t+nu Lr=N(u) gives
  d(w S_h(r_j))+w D_h(r_j)dt+dB_mem(r_j)
    = w P_h[r_j]dt +w E_old,j dt,
  E_old,j=<N(u)-N(r_j),q_h(r_j)>.
The dB_mem(r_j) uses the SAME record M,w,h, not a record of the isolated fresh field. E_old,j is absolutely paid on these gates: in raw transport (v.grad)r pairs to zero with q_h(r), while (r.grad)v is integrated by parts to move the gradient to q_h(r); ||Dq_h(r)||<=C|r| hence cost <=C V_i ||r||_4^2||grad r||_2<=C V_i M^(5/4). Old self and mixed pressure contributions obey the same crude upper. The summable first exponent in section 3 applies.

The actual Hessian Dq_h is globally Lipschitz in the velocity with uniform constant in h (direct differentiation of the radial coefficients; both vanish appropriately at the threshold). Thus
  |D_h(u)-D_h(r_j)|<=C nu[V_i M_j + M_j^p sqrt(M_i M_j)],
using velocity and gradient bounds; its weighted integration powers eta+2-3p and eta/2+3/2-2p are summable for p=7/8, eta=1/5 (also for uniformly fast p above fixed .75 with eta small). No physical reserve allocated; this compares the SAME viscosity in two exact representations.

At any actual shared endpoint and throughout the stage, MVT on convex radial scalars gives
  |S_h(u)-S_h(r_j)|+h|J_h(u)-J_h(r_j)| <= C U0 V_i.
Indeed the gradients of S_h and of h J_h are bounded by C|z|^2 along velocity segments. Therefore the difference of the original and fresh record memories over stage j is <=C w_j M_j^eta (use total dlog M=log 2) and the anchor-change boundary terms are of the same order. Their cumulative bound O(M_N^eta/(1+N)) is little-o(Q_N) at p=7/8, eta=1/5<1/4. It is not necessarily finite. The signed exact sum across stages contains
  sum_j w(b_j)[S_h(r_j)(b_j)-S_h(r_(j+1))(a_(j+1))].
Each correction compares two decompositions of the very SAME endpoint; none can be deleted without the estimate just proved. The completed telescope yields
  R_N = sum_j [int_(I_j) w P_h[r_j]-B_mem,j(r_j)] + o(Q_N)
      = w(b_N)S_h(r_last)(b_N) + sum_j int_(I_j)w D_h(r_j) + o(Q_N)
on the entire fixed-p gated chain, with finite starting constants absorbed. All anchor jumps and nonlinear errors are included in o(Q_N). This does **not** make the positive viscous term small: by f12d0d and the summable difference it retains the required leading growth. It identifies exactly why removing old heat and telescoping the cubic pressure cannot by themselves deliver the desired small-o upper. At p_j->1 endpoint/memory error rates need separate control, so keep original B_mem and the exact boundary terms; do not claim a uniform little-o of a vanishing power.

## 6. CORE adverse local pressure check; remaining cumulative target
The earlier strict pressure-positive periodized field V0(z)+epsilon v(x,y) of f1409357 has Euler Z'=0. CORE added a small delta sin(x+z)e2. At first order in delta the new closed triad uses p=(0,0,1), q=(1,0,0), k=p+q: low lambda(p)=lambda(q)=1, high lambda(k)=2, receiver N_k=-i a epsilon e2/4 aligned with the new coefficient -i delta e2/2. Complete triad energy neutrality then gives strictly positive enstrophy production at that order; no other existing pair gives the new receiver at first order. Pressure remains strictly positive by the earlier strict margin and continuity. The same compact spectral-envelope localization of the prior actual R^3 witness transfers both strict signs at the initial time. A short smooth Euler interval with both strict signs exists; smooth finite-time NS-to-Euler convergence for vanishing rescaled viscosity retains positive local cubic pressure. Varying-data NS scaling then has local pressure order M^(3-3p), potentially larger than the D3 scale M^(2-2p). This is an adverse test of any proposed local instantaneous O(epsilon_j) pressure upper from positive transfer alone, NOT a full first doubling or same-fluid infinite history; cannot infer R_N sign after actual record memory.

Thus the desired R_N=o(2^(N/4)/N) is STILL OPEN. The analytical and numerical common object is Rsharp exactly modulo the already paid bounded partition in R^3, and the same exact pressure/memory/viscous identities are retained in native Galerkin subject to its correction and time-discretization error. The fresh pressure triple cannot be erased by assumed decorrelation or by treating finite-energy regeneration as a linear independent force. Nonconforming scales have only the unconditional old-donor reduction above. No new master reserve, no global regularity claim.
