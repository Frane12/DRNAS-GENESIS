# DRNAS A — independent sign audit and one-fluid, one-sphere opposed-phase control

31 Dec 2026. **DOKAZANO:** algebra (1)–(14) of supplied note under its hypotheses, including exact finite-energy local controls; new stronger same-fluid control with both signs simultaneously on the SAME global sphere. **OPEN:** cumulative upper cap for the real ideal numerator, including the weaker cap log 2+η, η<δ. A remains OPEN; B deferred; ¾D₃ untouched. No new time simulation claimed.

Bases: [supplied note](https://github.com/Frane12/DRNAS-GENESIS/commit/b3427d390775a6b0f742a471b39bddf0d0b6e0ee), [L1–L10 and same-cylinder gate](https://github.com/Frane12/DRNAS-GENESIS/commit/96213e5a0d3afba8f19ca9fa1800aaadf016f905).

## 1. Independent desk audit of the supplied note

- (1) exact: \(\|\nabla\omega\|_2^2=\|\Delta u\|_2^2\) by solenoidality; the positive deficit has both strain-alignment and directional-gradient components. (2) exactly telescopes log Z, all negative returns included, and (3) follows from G3 and Z≤2R_j. No new proof of G3 in the supplied note. Its (4) is a valid, weaker **sufficient** cap: once the lower gap δ>0 is fixed, any genuine cap log 2+η with η<δ on the identical numerator and common blocks suffices. For the high field keep the already established absolute signed low-cut error and Z≥c_M R_j; do not identify Q(v_j) with high-storage derivative.
- (5)–(8) independently differentiated. With \(A_{ij}=\partial_jw_i\), the nonzero entries at 0 are \(A_{13}=\sigma/\sqrt2,\ A_{21}=\sigma,\ A_{32}=\sigma/2\). Thus q=tr(A²)=0 everywhere and \(\partial_tq(0,0)=-2\operatorname{tr}A^3=-6A_{13}A_{21}A_{32}=-\sigma3\sqrt2/2\) for the periodic pressure-zero initial field. The transport and diffusion of q vanish there, as does \(\sum_i\operatorname{tr}((\partial_iA)^2)\) because the same cyclic pattern persists under spatial differentiation. Vorticity at 0 is \(\sigma(1/2,1/\sqrt2,1)\); the only nonzero derivatives are \(\partial_2\omega_1=\sqrt3/2\), \(\partial_3\omega_2=-\sigma/\sqrt2\). Consequently \(|\nabla\omega|^2=5/4\), \(|\nabla|\omega||^2=1/4\), and \(d_{\rm dir}=1\). Direct dot product gives \(-w\cdot\nabla e=\sqrt3/4\), e(0)=5/8. Independent numerical evaluation of these algebraic quantities agrees, not an NS simulation.
- (9) curl of the indicated bounded periodic potential is exactly w; curl of its smooth compact cutoff is exactly solenoidal and equal to w inside the plateau. (10) valid: for first and second pressure derivatives, compare full periodic stress and cutoff stress in the derivative Riesz kernel. Their difference vanishes locally and the derivative kernel tail is absolutely integrable \(O(|x|^{-3-k})\), k=1,2. The periodic stress can be treated by its finite Fourier modes; its pressure gradient vanishes and constants do not matter. The cutoff derivative contributions are included in the stress.
- (11) use the full q equation \((D_t-\nu\Delta)q=-2\operatorname{tr}(A^3)-2\operatorname{tr}(AH_p)-2\nu\sum_i\operatorname{tr}((\partial_iA)^2)\). The last local term still vanishes at the plateau, and the Hessian error is O(R^-2). Actual canonical pressure includes the outer cutoff.
- (12) Taylor: \(\bar B=B(0)+O(\rho^2)\), \(u_r=w(0)\cdot\theta+O(\rho)\), and \(\int_{\mathbb S^2}\theta_i\theta_j\,d\theta=(4\pi/3)\delta_{ij}\). This gives \((\pi\sqrt3/3)\rho+O(\rho/R+\rho^2)\), positive for fixed large R and then small ρ. (13) direct along e₃ gives \((\sqrt3/4)\rho+O(\rho/R+\rho^2)\). All signs strict and persist into the genuine local smooth solution. (14) chain rule, at t=0 and reference T=1, gives Q_s=q_t because q and its spatial gradient vanish on the initial plateau. A fixed sufficiently short d_* with the backward shifted times remaining inside the smooth interval gives the stated uniform sign of the difference quotient.
- **Scope:** two separate valid finite-energy controls, opposite q_t even with favorable Bernoulli correlation and directional loss, not an infinite-record counterexample and not evidence for a singular trajectory. No relation to a physical singular T in these short-time examples; the time T=1 is only a coordinate choice.

## 2. Stronger countertest: the SAME fluid and the SAME fixed sphere

We now place the opposed phases in one solenoidal compactly supported field. The previous derivative pressure estimate alone would not ensure positivity versus the *whole-sphere* Bernoulli mean. We first determine the local canonical pressure constant and then control the common sphere mean explicitly.

### 2.1. Absolute canonical pressure at a compact packet center

Let \(u_{\sigma,R}\) be the field in (9) with a smooth compact cutoff. Its leading stress is \(\chi^2(x/R)\,w_\sigma\otimes w_\sigma\) plus an error \(E_{\sigma,R}\) supported in the transition shell \(R\le |x|\le2R\), bounded by C/R. This follows by the exact curl product and the bounded vector potential. The periodic stress has finite Fourier series and isotropic mean \((1/2)I\): each component sin² has mean 1/2, and cross-component products integrate to zero. Write \(w_\sigma\otimes w_\sigma=I/2+T_{\rm osc}\).

For the canonical pressure \(p=\sum_{ij}\mathcal R_i\mathcal R_j(u_i u_j)\) (ν=1), the mean portion gives **exactly** \(-\chi^2(x/R)/2\), since \(\sum_i\mathcal R_i^2=-I\). Each nonzero Fourier mode of \(T_{\rm osc}\) has zero pressure projection because the periodic q is identically zero. At the packet center the local delta contribution from a difference vanishing inside B_R is absent. For a finite nonzero Fourier mode k, compare the truncated stress with its untruncated oscillatory mode:
\[
\int K_{ij}(-y)(\chi^2(y/R)-1)e^{ik\cdot y}dy.
\]
Use the usual order -3 physical Riesz stress kernel away from 0. Integrate once by parts along \(k/|k|^2\) (boundary at infinity vanishes like inverse radius). The derivative kernel tail has integral O(1/R); the derivative of cutoff in its shell contributes O(1/R). This yields an O(1/R) estimate for each finite mode, so no improper, nonoscillatory r^-3 constant is discarded. The transition error \(E_{\sigma,R}\) has pressure at the center bounded O(1/R) by its annular support, kernel and amplitude. It follows for the actual canonical pressure, in both packets, that
\[
\boxed{p_{\sigma,R}(0)=-1/2+O(R^{-1}),\qquad
B_{\sigma,R}(0)=5/8-1/2+O(R^{-1})=1/8+O(R^{-1}).}\tag{C1}
\]
This is a finite-energy pressure calculation including the isotropic cutoff contribution; using the periodic pressure constant 0 for the compact packet would be incorrect.

### 2.2. Both packets in the one velocity field

Fix a sufficiently large R, then choose D≫R. Let \(x_+=D e_3,\ x_-=-D e_3\) and \(\mathcal R=\operatorname{diag}(1,-1,-1)\), a proper rotation. Define
\[
u(x,0)=u_{+,R}(x-x_+)+
\mathcal R\,u_{-,R}(\mathcal R^{-1}(x-x_-)).
\]
Disjoint supports, hence exact solenoidality, smooth compact support, finite energy and no cross stresses at t=0. The nonlinear canonical NS pressure is linear in the *sum* of the two stresses at this initial instant; thus the second packet contributes to the first center pressure O(R³/D³), gradient O(R³/D⁴), Hessian O(R³/D⁵), and conversely. No splitting of their future NS development is made.

At x_± the radial direction relative to the single global center x_*=0 is ±e₃, and the chosen rotation ensures \(u_r=-\sqrt3/2\) at BOTH. Rotations preserve the scalar q_t and d_dir at the respective plateau centers. The actual scalar Poisson source is q=0 in both neighborhoods, and by the full q equation,
\[
q_t(x_\pm,0)=\mp3\sqrt2/2+O(R^{-2}+R^3/D^5),\qquad d_{\rm dir}(x_\pm,0)=1.
\tag{C2}
\]
The two signs are opposite.

To evaluate the *same* Bernoulli mean \(\bar B(D)\), consider the full sphere \(|x|=D\). The velocity support intersects it only in two angular caps of area O((R/D)²) in the unit-sphere measure. Its kinetic contribution has this bound. For pressure of each fixed compact packet, its smooth pressure sup on a cap of physical radius 4R is a finite constant depending on R, independent of translation or rotation. Elsewhere the canonical kernel bounds pressure by \(CR^3/\operatorname{dist}(x,x_\pm)^3\). On the sphere, the angular measure at distance ℓ from a fixed point on the sphere is \(2\pi\ell\,d\ell/D^2\). Integration from 4R to 2D and the cap area yield an O_R(D^-2) bound on the absolute mean. Thus
\[
|\bar B(D,0)|\le C_R D^{-2}\to0 .
\]
Combining (C1) with the actual contributions from the other packet gives \(B(x_\pm,0)-\bar B(D,0)\ge1/16\) after choosing R then D large enough. Therefore on the actual one sphere,
\[
\boxed{-(B-\bar B)u_r(x_\pm,0)\ge\sqrt3/32>0,\quad
 d_{\rm dir}(x_\pm,0)=1,\quad
 \operatorname{sgn}q_t(x_+,0)=-\operatorname{sgn}q_t(x_-,0).}\tag{C3}
\]
This uses a single canonical pressure for the whole field and a single sphere mean, not separate regional pressure gauges. The full unforced NS solution is locally smooth; all strict properties persist in two smaller open cylinders on a common positive time interval. With reference T=1, Q_s=q_t initially at both plateau centers. Choose one common small d_* and interior time interval; both \(D_dQ\,[-(B-\bar B)V_r]\) products still have opposite signs for every 0≤d≤d_* in their respective cylinders.

**Limitations:** the supports are disjoint only at the initial instant, and this calculation makes no claim that the later flows evolve independently. It proves simultaneous *local* favorable correlations, not the sign of the entire sphere integral in the two-packet example. No infinite records, uniform M across a family, or terminal singular profile is constructed.

## 3. Consequence for the log 2 cap

The two-zone control removes an even stronger possible pointwise argument: the same fluid, same center, same radius, same time and same full pressure can admit opposite signs of the alleged mixed Poisson/Bernoulli phase while the other two required local mechanisms coexist. Therefore a proof of (4) cannot use mere simultaneous sign/magnitude conditions on the source, the Bernoulli flux and the directional cost. Their **signed net selection over the full orbit**, including all negative and positive zones and returns, must be controlled. No pointwise obstruction to actual cumulative compensation was found.

The real numerical/analytic target remains the same numerator at the block level. The required cap can be log 2+η for any η strictly below the already established path-dependent positive gap δ, not necessarily exactly log 2. The normalized threshold is on the ideal numerator, not the true net Q, which telescopes identically. Do not book the viscous direction term again. A OPEN; B deferred; ¾D₃ unchanged.
