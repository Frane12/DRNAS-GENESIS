# GENESIS — global observation: critical-parameter distance and signed p3 budget

31.12.2026. Follow-up to [homotopy gate H1](MIDDLE_GENESIS_SIGNED_P3_MOVING_BAND_AND_HOMOTOPY.md) and [Angela audit](MIDDLE_CORE_ANGELA_THREE_AUDITS_AND_WEIGHTED_ACTION.md). Full unforced incompressible NS on R³, fixed ν>0. One fluid per parameter, no artificial sources, no discarded returns. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Common observation horizon and first critical parameter

Use the approved compact smooth initial homotopy u0^ε, ε∈[ε0,1], with small ε0 already certified. It is Lipschitz in L³ and continuous in H^s on this compact interval (take smooth compact/Schwartz seed and bounded Leray projection). Let H=T_safe be the common energy-based deadline from H1, Emax the common kinetic energy cap, and R=7.36796 (strictly below the audited threshold). For each regular parameter, ordinary energy ensures entry into ||u||3<Rν/2 strictly before H; the p3 balance makes that basin invariant. Let εc be the right endpoint of the connected component of regular parameters containing ε0. If this endpoint is not regular, all ε<εc sufficiently near it in the component are regular, but εc has a finite maximal smooth time T*<H (also if T*=H, the energy argument already enters the basin before H). No claim that every larger parameter is singular. If no such nonregular endpoint exists, the path reaches ε=1. The goal is to exclude the *first* such endpoint.

## 2. New relative p3 criterion using the actual signed budget, not ∫||∇V||∞

Let V be any full regular NS reference on [a,H], u the maximal smooth solution from a nearby smooth solenoidal datum at a, w=u−V, y=||w||3. Both pressures are actual; decompose their difference p(u)−p(V)=p(w)+p_cross with
\[
p_{\rm cross}=\sum_{i,j}R_iR_j(V_iw_j+w_iV_j).
\]
Here R_i denotes the Riesz transform (not a record). The difference solves
\[
(\partial_t+u\cdot\nabla-\nu\Delta)w=-(w\cdot\nabla)V-\nabla p(w)-\nabla p_{\rm cross}.
\]
Test against q=|w|w; divergence of u removes the drift. Use the existing exact D(w)=∫[r|∇w|²+r|∇r|²], r=|w|, and self-pressure bound |J3(w)|≤yD(w)/R. All mixed sources come from this same pair of trajectories. Integration by parts (div w=0) gives
\[
|\langle q,(w\cdot\nabla)V\rangle|
 \le 2\int |V|r^{3/2}\sqrt r|\nabla w|
 \le 2(3S/2)^{1/3}\|V\|_9\, y\,D(w)^{2/3}.
\]
Indeed Hölder 9,18/7,2 and interpolation of g=r^{3/2} between L² and L⁶ with weight 1/3 give ||g||18/7≤(3S/2)^{1/3} y D^{1/6}. Here S=(2/π)^{2/3}/√3 is the same Sobolev constant as CORE; using D≥D_m is deliberately conservative.

For cross pressure use the heat multiplier bound of [Hytönen §2](https://arxiv.org/pdf/0809.3127#page=3), already audited in CORE. On full tensors the gradient-block contraction A(Z)_i=−Σ_j(Z_j)_{ij} has norm ≤√3. For p=3, p*−1=2, so the scalar double-Riesz contraction is bounded by 2√3 on Frobenius L³ (no sharpness claim). Thus ||p_cross||3≤4√3||V||9||w||9/2. Since div q=w·∇r,
\[
\|\operatorname{div}q\|_{3/2}\le y^{1/2}D^{1/2},\qquad
\|w\|_{9/2}\le y^{1/2}\|w\|_9^{1/2}
 \le (3S/2)^{1/3}y^{1/2}D^{1/6}.
\]
All weak chain rules valid at r=0 by smooth regularization or a.e. derivative. No boundary terms at infinity by H^s approximation. Therefore
\[
\frac13(y^3)' +(\nu-y/R)D(w)
 \le C_0\|V\|_9 y D(w)^{2/3},\quad
 C_0=(2+4\sqrt3)(3S/2)^{1/3}. \tag{G1}
\]
On bootstrap y≤Rν/2, Young aD^{2/3}≤νD/4+64a³/(27ν²):
\[
\frac13(y^3)' +\frac{\nu}{4}D(w)
 \le \frac{64 C_0^3}{27\nu^2}\|V\|_9^3 y^3. \tag{G2}
\]
Using ||V||9³≤(9/8)S²D(V) from CORE (this uses only the actual p3 D of the reference), define
\[
B_V(a,H)=\nu^{-2}\int_a^H D(V),\quad C_s=\frac83 C_0^3 S^2<223.
\]
Then y(t)≤y(a)exp(C_s B_V(a,H)). Strict initial ball
\[
\boxed{y(a)<\frac{R\nu}{4}\exp[-223 B_V(a,H)]} \tag{G3}
\]
guarantees y<Rν/4 for every smooth prefix through H and finite ∫D(w) by G2. Hence ∫||u||9³ finite on these prefixes; the CORE enstrophy log inequality bounds X and continuation extends to H. If V(H) in the strict Rν/2 basin, then ||u(H)||3<3Rν/4 and the same exact p3 sign gives global regularity. Degenerate y=0 is handled by uniqueness/gronwall for y³. No assumption of previously regular u across H. G3 uses the same p3 dissipation, not a second balance or any reserve. Constants intentionally conservative, numerical rounding checked C_s≈222.0396619665; 223 can also be verified symbolically since S³=4/(3√3 π²) and C_s=4(2+4√3)^3 S³.

## 3. Necessary logarithmic pressure cost of the first critical parameter

Assume a nonregular εc exists. Let V=u^ε for ε in its regular component, and u_c the critical evolution. Fix any a<T*. Continuous strong local dependence in H^s on this compact regular prefix (standard smooth NS energy estimate for differences, Gronwall with finite reference H^s, bootstrap) gives
\[
\|V(a)-u_c(a)\|_3\le L_a|\epsilon-\epsilon_c|
\]
for nearby ε, with L_a finite and independent of ε. At a=0 this is simply the initial homotopy Lipschitz constant. If G3 held for u_c(a), it would prove its regularity, contradiction. Thus for d=|ε−εc| sufficiently small,
\[
\boxed{B_V(a,H)\ge \frac1{223}\log\frac{R\nu}{4L_a d}.}\tag{G4}
\]
This holds for every fixed a<T*, not just initial time. If L_a=0, equality of data at a gives uniqueness and directly excludes that critical parameter. Same threshold irrespective of A/B record clock. Exact signed p3 balance (all decreases including recovery):
\[
\nu^{-3}\int_a^H J_3(V)\,dt
=B_V(a,H)+[L_3(V(H))-L_3(V(a))]/\nu^3.
\]
The two endpoint terms are uniformly bounded for fixed a<T*, the first by the common safe basin and second by smooth prefix dependence. Consequently a first critical parameter requires
\[
\boxed{\nu^{-3}\int_a^H J_3(V)\,dt
\ge \frac1{223}\log(1/d)-C_a.}\tag{G5}
\]
The signed integral is **over complete regular observation trajectories**, not a singular extrapolation. It includes all subsequent recovery and jojo effects. In particular P/B→1 for the signed integral P=ν^-3∫J3 and B=B_V as ε→εc: endpoint discrepancy bounded. Ratio tending to 1 is necessary under a first critical parameter, not evidence that such a parameter exists.

This weakens the old uniform cap goal: along even one sequence in the regular component approaching εc, a proven liminf of P/log(1/d) strictly less than 1/223 (in particular P=o(log(1/d))) excludes εc. We do not have such a bound. A generic theorem of openness does not establish this as an upper rate. No finite sampling in ε can exclude a first critical parameter.

## 4. Physical localization of the unpaid signed pressure (no further probes)

Fix M>0 and split q(V)=q 1_{|V|≤M}+q 1_{|V|>M} in the actual work, not in the equation. For low amplitude,
\[
\|q1_{|V|\le M}\|_3^3=\int_{|V|\le M}|V|^6\le M^4(2E_\max).
\]
Full Poisson and Calderón–Zygmund give ||∇p||3/2≤C||V·∇V||3/2≤CS X, X=||∇V||². Thus
\[
\int_a^H |J_{3,\le M}|\le C M^{4/3}(2E_\max)^{1/3} E_\max/\nu .
\tag{G6}
\]
This is uniform in ε and has no terminal-dependent Gram constant. From G5, the high-amplitude part of the **signed same-pressure** contraction must grow at least logarithmically for any fixed M:
\[
\nu^{-3}\int_a^H J_{3,>M}\ge \log(1/d)/223-C_{a,M}. \tag{G7}
\]
Even increasing M(d)=o(log(1/d)^{3/4}) for fixed physical units leaves the leading coefficient unchanged. The mask is only on q; pressure still sees the entire fluid, neighboring zones, and all frequencies. It is not a decomposition into autonomous fluids. No boundary integration by parts across this mask. G6 neither bounds the high part nor proves its sign at any instant. 

## 5. Status / adversarial checks

DOKAZANO (conditional only on existence of indicated smooth reference/prefix): G1–G3 relative continuation ball, G4–G5 necessary critical-distance logarithmic budget, G6–G7 low-amplitude paid and high-amplitude necessary. 
- Equal initial fields cannot create a fake critical point; local uniqueness.
- A regular parameter approaching an endpoint can have arbitrarily large integral in these estimates even though its final L³ is small. Signed balance only proves P−B bounded; it does not cap either. Scalar budget functions with B∼log(1/d) and P=B+O(1) meet the necessary inequalities; they are not NS paths, so the new bound is not a contradiction.
- All statements apply to full R³ trajectories; no periodized/Galerkin test is promoted. No simulation performed in this analytic follow-up.
- Existing global small-basin and log-enstrophy criteria from CORE are used, not assumed uniform over the family. For context the classical endpoint regularity theorem is [Escauriaza–Seregin–Šverák (2003)](https://doi.org/10.1070/RM2003v058n02ABEH000609); it also requires bounded critical norm and does not supply the missing uniform cap.

**OPEN first missing inequality:** derive a sublogarithmic (or strictly smaller leading-coefficient) upper bound for the signed high-amplitude pressure work G7 along some sequence of regular parameters towards a hypothetical first critical point. Need actual regeneration, pressure and surrounding-zone dynamics; parameter compactness and low-amplitude energy alone cannot establish that upper bound. No claim of global proof. ¾D₃ strictly untouched.
