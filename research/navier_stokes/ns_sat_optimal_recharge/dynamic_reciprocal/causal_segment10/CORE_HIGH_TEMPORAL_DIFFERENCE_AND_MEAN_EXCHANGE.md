# CORE: exact relative-time difference laws and genuine high-spatial growth

28 Dec 2026. **PROVED exact signed exchange, uniform temporal translation clock, and actual local R³ relative energy growth witness.** No new J_E/A or 3/4 D3 debit. Same fluid at two genuine physical times, no arbitrary adjoints. Global regularity remains open.

## 1. Exact fixed-lag relative and mean equations

Fix τ>0 and let t,t+τ belong to a smooth NS interval. Write v(t)=u(t+τ)−u(t), a(t)=[u(t+τ)+u(t)]/2, π=p(t+τ)−p(t), pbar=[p(t+τ)+p(t)]/2. Then
v_t+(a·∇)v+(v·∇)a=−∇π+νΔv,
a_t+(a·∇)a+(1/4)(v·∇)v=−∇pbar+νΔa.
Both a,v divergence free, full original pressures retained with
−Δπ=∂i∂j(a_i v_j+v_i a_j),
−Δpbar=∂i∂j(a_i a_j+v_i v_j/4).
No pressure assumption or local closure. These derivatives are simultaneous translation in both physical times, with τ fixed. If a lag or a mask is moved, its actual derivative must be included; the following estimates do not differentiate movable lags.

The exact energy exchange C(t)=∫v·S_a v is signed:
(1/2)(||v||²)' +ν||∇v||²=−C,
(1/2)(||a||²)' +ν||∇a||²=C/4.
This follows using integration by parts of full solenoidal transport; pressure vanishes only in these exact L² contractions. Combining mean plus one quarter difference energy cancels C, and recovers the average of the two physical energy laws with their exact viscosity once. No inference that either exchange sign is fixed. For any fixed scalar Fourier projection P_H commuting with derivatives,
(1/2)(||P_Hv||²)' +ν||∇P_Hv||²=−<P_H[(a·∇)v+(v·∇)a],P_Hv>.
Pressure again vanishes against the actual solenoidal projected receiver. The advective term of a·∇P_Hv is skew, leaving [P_H,a·∇]v in its place. All cross-scale transport remains in this fixed-projection commutator and in P_H(v·∇a). If P_H varies with time, additionally retain <(P_H)'v,P_Hv> in derivative. This energy controls only its own signed temporal integral, not total positive source or a two-time weighted adjoint Gram.

For actual gradients, differentiating the relative PDE retains the true terms
(∂t+a·∇−νΔ) ∂k v_i = −(∂k a_j)∂j v_i−(∂k v_j)∂j a_i−v_j∂j∂k a_i−∂k∂iπ.
Thus gradient difference contains both mean deformation and mean higher derivatives with no universal sign. The full pressure Hessian contracts to zero in the full ∇v energy after summing and integrating by parts, but is not pointwise zero or erased from its evolution. For a fixed spectral projector all these statements retain its commuting pressure contraction and transport commutator. No assumption of time-locality.

## 2. A genuinely uniform small-lag time translation bound, and what it cannot do

On any smooth finite prefix below a hypothetical finite T*, U≤U0, ∫Z≤U0/(2ν). On R³ by full projected product and Sobolev interpolation,
||N||_(H^-1)≤C||u||₄²≤C U^(1/4) Z^(3/4),
||νΔu||_(H^-1)≤ν√Z.
Consequently u_t has a uniform L^(4/3)(0,T;H^-1) bound depending only on U0,ν,T. Time convolution of u_t by the interval indicator of length τ (extend the derivative by zero outside the available times and estimate only times for which both endpoints exist) has L²_t H^-1 norm ≤τ^(3/4)||u_t||_(L^(4/3) H^-1), by Young in time 1+1/2=1/(4/3)+1/(4/3). Since ||v||²≤||v||_(H^-1)||v||_(H^1) by Fourier Cauchy, and
∫||v||_(H^1)² ≤4∫_0^T (U+Z) ≤4(TU0+U0/(2ν)),
a second time Cauchy gives
∫_0^(T−τ)||u(t+τ)−u(t)||² dt ≤ C(U0,ν,T) τ^(3/4).
Uniform in finite prefixes, no future norm, no U floor. Also the true high tail for fixed Λ>0 obeys
∫||P_(λ>Λ)v||² ≤Λ^-1∫||∇v||² ≤ 2 U0/(νΛ).
These are alternative ordinary regularity consequences of the energy class, not allocations of the protected master viscosity.

The signed exchange integrals themselves are bounded by endpoint energy and the genuine diffusive integral, both globally and for every fixed high projection, by the identities above. Positive and negative variations separately are NOT thereby bounded. In particular a finite (even vanishing as τ→0) ∫||v||² does not control critical high Gram, with growing receiver multipliers and two-time projected force. For actual N(t+τ)−N(t) the exact product difference is −Π div(a⊗v+v⊗a); its pointwise Fourier estimate carries |k|:
|Nhat(t+τ)−Nhat(t)|≤(2π)^(-3/2)|k|(√U(t+τ)+√U(t))||v||₂.
This by itself only pays fixed bounded receiving ranges; as λ grows the multiplier is not bounded by the ordinary translation norm. The existing scalar coherent Gram model remains compatible with these types of finite clocks. No direct implication of a disappearing intermediate high Gram is valid from the displayed L² estimates alone.

## 3. Exact pressure-bearing high difference growth on a real same-datum local history

Use the normalized 2π-periodic reference with positive wavevectors p=(1,0,0), q=(0,1,0), r=(1,1,0), s=(1,0,1) and complex amplitudes
a_p=(0,1,1), a_q=(1,0,1), a_r=i(1,−1,1), a_s=(1,1,−1);
a_(−k)=conj(a_k). All divergence constraints hold exactly, and the wavevectors span 3D. For the full Leray bilinear B(u,w)=−Π(u·∇w), coefficients
Bhat_k=−i Π_k Σ_(p+q=k) (a_p·q) b_q.
Set N=B(u,u), N′N=B(u,N)+B(N,u). Exact rational sums verified by CORE_high_temporal_difference_rational.py:
<N,N′N>=356/15>0;
<P_H N,P_H N′N>=344/45>0 for H={|k|²>11/2};
<∇P_H N,∇P_H N′N>=688/15>0.
The chosen cutoff strictly separates the relevant integer shells; zero mean of N is exact from divergence. All projected output coefficients in both bilinear steps are included, including full pressure. These are exact finite polynomial identities, not simulations.

Transfer to finite-energy R³ using a real even C∞ bump φ compact in unit ball and positive near the origin:
û_η(k)=η^(−3/2) Σ_(d∈signed modes) Π_k a_d φ((k−d)/η).
It is Schwartz, real, exactly divergence-free, genuinely 3D, and has finite energy. For sufficiently small fixed η, all nonzero output centers stay on their original sides of H. In each quadratic convolution output near a center K, substitute k=K+ηz and p=d+ηx. The two amplitude factors η^−3 cancel convolution volume η³; the Fourier shape converges uniformly on compact rescaled support to C_F n_K (φ*φ)(z), where C_F=(2π)^(-3/2). In the cubic N′N, amplitudes contribute η^−3/2 times η³, so its rescaled shape after division by η^(3/2) tends to C_F² (n′n)_K (φ*φ*φ)(z). For any zero intermediate center the quadratic force vanishes at leading order because the output divergence symbol contributes O(η); Leray projection remains bounded even near zero. Such terms are o(1) after normalization in cubic convolution. Nonclosed centers have disjoint support; nonzero-center pressure multipliers converge uniformly by smoothness. Thus dominated convergence gives for each of the above contractions, divided by η^(9/2), the respective exact periodic rational sum times the common strictly positive factor
C_F³ ∫(φ*φ)(z)(φ*φ*φ)(z) dz.
For the full unfiltered contraction any zero output center contributes o(1) by the same output divergence bound. For gradient weighted contraction |k|²→|K|². All three strict signs therefore transfer to actual R³ profiles at sufficiently small fixed η. This is not a periodic solution localization over long time; only exact initial spatial contraction signs are transferred.

Fix ν>0. For a large amplitude α>0 take the actual local smooth NS solution starting from u0=αu_η. Write Fν(u)=N(u)−νLu. At t=0, u_t=Fν(u0) and u_tt=DFν(u0)Fν(u0). The contraction <P_H u_t,P_H u_tt> is a real polynomial in α whose leading term α^5<P_H N(u_η),P_H N′(u_η)N(u_η)> is strictly positive. All terms with one or more ν factors have degree at most four, finite coefficients by Schwartz smoothness. Consequently for large enough fixed α it is strictly positive. The same holds for full L² and high H¹ contractions using the two other strict coefficients. No viscosity is set to zero in this actual NS witness.

Now choose a small fixed physical lag τ>0 within that true local solution. As τ→0, v(t)/τ→u_t(t), v_t(t)/τ→u_tt(t) in the required Sobolev spaces, because the solution is initially smooth and the one-sided derivatives exist. Hence
(1/(2τ²)) d/dt ||P_H v(t)||² at t=0 → <P_H u_t(0),P_H u_tt(0)> >0,
and likewise for full L² and high gradient energy. For one sufficiently small **fixed** τ>0 these three exact derivative signs remain positive on a nonempty local interval by continuity. In particular C(t)<0 in the unfiltered relative energy equation even with the true ν||∇v||² included. There is no universal relative-energy damping (nor universal high-spatial relative-energy damping) for differences of the same fluid at two actual times. By standard NS rescaling u_l(x,t)=l u(lx,l²t), ν unchanged, the high spatial cutoff scales to (11/2)l² and lag to τ/l², preserving the derivative signs at arbitrarily high absolute frequencies. Each spatially rescaled datum is different; the strict local lag witness itself uses only one fixed smooth initial field and one actual history.

This refutes blanket local sign assumptions, not a uniform data-dependent cumulative bound or the existence of a weak record subsequence. The previous explicit coherent distinct-donor R³ witness also demonstrates temporal phase coherence over genuine same-history windows, and the scalar countermodel isolates its possible persistence at the scalar clock level; neither gives infinite actual NS regeneration. A new fully coupled phase mechanism is still needed. GLOBAL REGULARITY — OPEN.
