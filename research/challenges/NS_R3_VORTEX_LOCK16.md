# NS R3 VORTEX-LOCK16 — pressure and net-growth barriers are not absorbing

Research-only successor to LOCK15 #249, head 4a25f66b288341c18b362ec87aa3dbca546a1786, whose arithmetic CI 47503027242 succeeded. Unforced incompressible R3, fixed nu>0, normalized Poisson pressure, smooth solenoidal finite-energy data. Local strong existence is used only to identify actual time derivatives at t=0. No claim of novelty or global proof. No changes to main, active registry, scheduled orchestration or proof memory.

## 1. Definitions, exact heat response and sign seed

Let W=integral |u|^3, D=integral |u|(|grad u|^2+|grad |u||^2), P=-integral |u|u.grad p, F=P-nu D. Then W'=3F. Pressure is the full normalized quadratic Poisson pressure. Use G(u)=nu Delta u-P_L(u.grad u), Q(u)=DP(u)[Delta u]. Thus P'=nu Q+DP(u)[-P_L(u.grad u)]. P and Q are odd under sign reversal of u. For positive amplitude A and length R, P(Au(x/R))=A^4 R^2 P(u), Q(Au(x/R))=A^4 Q(u), D(Au(x/R))=A^3 R D(u). Time derivatives below are not derivatives of an assumed invariant shape.

Use the LOCK15 Gaussian seed w=e^(-r^2)(-y,x,0), d=curl(z w), u_e=w+e d. The previously derived pressure first variation, independently replayed in the script, is P(u_e)=c e+o(e), c=pi^2/256>0. The functional is continuously differentiable in e near zero, since j(u)=|u|u is C1 and pressure quadratic. Exact identities Delta w=-8w-2x.grad w and Delta d=-12d-2x.grad d give heat evolution H_s u_e=a^-2 (w+(e/a)d)(x/sqrt(a)), a=1+4s. Therefore
 P(H_s u_e)=a^-7 P(u_(e/a)),
 Q(u_e)=-28P(u_e)-4e dP(u_e)/de=-32c e+o(e).
For sufficiently small positive e, P>0 and Q<0. Both signs persist under sufficiently accurate smooth compact solenoidal approximation. For example cutoff the vector potentials (0,0,e^(-r^2)/2) of w and z w of d, then take curls. The approximations converge in Schwartz norms. The explicit estimates of LOCK15 and the L2 pressure pairing imply continuity of P and Q; no numerical cutoff error or explicit cutoff radius claimed.

## 2. Separation lemma for initial states (not independent NS solutions)

Take fixed compact smooth solenoidal fields v,z and translate z a distance L. For sufficiently large L their supports are disjoint, so the pressure source and advection split exactly and D is additive. On each support the normalized pressure of the other field and its first two derivatives tend uniformly to zero by the separated Newton kernel. This gives
 P(v+a z_L)=P(v)+P(a z)+o(1),
 Q(v+a z_L)=Q(v)+Q(a z)+o(1),
 F(v+a z_L)=F(v)+F(a z)+o(1),
 DF(v+a z_L)[G(v+a z_L)]=DF(v)[G(v)]+DF(a z)[G(a z)]+o(1),
uniformly for a in a fixed compact positive interval. For the last identity G(v+a z_L)=G(v)+G(a z_L) exactly at disjoint supports; the other field contributes only its pressure gradient and derivatives on each support. The derivative of pressure is quadratic polarized in (u,G(u)); its mixed source products converge to zero in L2, so the pressure derivative pairing is controlled by L2 Riesz boundedness. The remaining cross pairings vanish by weak convergence of translations in L2. For D', differentiate its local expression |u||grad u|^2+sum_i (u.partial_i u)^2/|u| at u!=0. Its first variation is bounded by C(|h||grad u|^2+|u||grad u||grad h|). On u=0, grad u=0 almost everywhere and the derivative is zero there. This permits dominated differentiation for smooth states and uniform continuity under the indicated smooth compact approximations. It also proves decoupling of D' using uniform decay of the remote G and grad G on each support. All these estimates are at the initial state, not decoupled time evolution. Limits in L are taken after fixing the profiles, scales and amplitudes. No quantitative separation distance certified.

## 3. Counterexample to absorbing zero pressure work

Take a compact solenoidal seed v as in section 1, P(v)>0, Q(v)<0. Pair it with -a v((x-L e1)/R), R<1 fixed. At infinite separation P tends to P(v)(1-a^4 R^2), with a simple positive root a=R^-1/2. Q tends there to Q(v)(1-R^-2)>0. Continuity, a sign bracket around the simple root, and uniform separation imply that for some sufficiently large finite L one can tune a to give EXACTLY P=0 and Q>0. Then multiply the entire field by a small positive scalar b: P remains exactly zero, P'=nu b^4 Q+b^5 DP(u)[-P_L(u.grad u)]>0 for sufficiently small b. Such data have arbitrarily small critical L3 norm. Thus P<=0 is not forward invariant even for small smooth data; P becoming positive is not evidence of singularity. This is an analytical existence construction, not a numerically located root for finite L.

## 4. Stronger counterexample: even zero net cubic growth can become positive

Fix a compact smooth field v with F(v)=K>0 (take the positive P seed and multiply its amplitude until A^4 P>nu A^3 D). Its actual initial F' is finite. For the radial Gaussian swirl w of section 1, P(w)=0, D(w)=pi^2/6, W(w)=pi^2/36. Its heat directional derivative of D is -22D(w) by the same heat rescaling. Its inviscid directional derivative of D is zero: inviscid acceleration is axisymmetric poloidal, orthogonal to the azimuthal w; their gradient pairing is zero in cylindrical coordinates. Consequently the speed and its spatial gradient have zero first variation almost everywhere along that inviscid direction. The heat directional derivative of P is zero because heat preserves radial swirl. Write C=P'_Euler(w)<0; LOCK14 gives |C|<=5 pi^2 R_w/8<=pi^2/216 since R_w=integral_0^1 t^4/(3+2t^2)^3 dt<=1/135.

For z=A w(x/R) the full initial signed derivative is
 F(z)=-nu A^3 R D(w),
 F'(z)=22 nu^2 A^3 D(w)/R + A^5 R C.
Choose A=(K/(nu R D(w)))^(1/3). Then F(z)=-K, and F'(z)=22nu K/R^2-O(R^(-2/3)) tends to +infinity as R->0. For a fixed sufficiently small R, take compact smooth radial-swirl approximants, preserving P=0, with convergence of D and F' as justified in section 2. Adjust amplitude to match -K. Hence obtain a fixed compact z with F(z)=-K and F'(z)>|F'(v)|+1. Apply separation lemma to v+a z_L, tune a near 1 by the sign bracket from F(v)+F(a z)=K(1-a^3), and take finite sufficiently large L. The actual initial state then satisfies EXACTLY F=0, F'>0. This rules out any unconditional principle F<=0 => future F<=0. It does NOT rule out a different invariant, or a cumulative growth estimate, or global regularity. At t=0 W'=0 and W''>0; local smooth evolution has increasing W for sufficiently short positive times. No computed evolution, explicit smoothing radius, separation length, or finite-parameter sign certificate is claimed.

## 5. Next universal target

The LOCK15 tube is only a sufficient neighborhood at an instant; it must not be assumed invariant. LOCK16 demonstrates that even zero total P or zero total F is insufficient as a permanent structural barrier. The relevant target is bounded cumulative positive work (or a weaker signed upper budget) not pointwise passivity: a uniform upper bound for integral_0^t F(s)/(nu^3+W(s)) ds on every finite maximal prefix implies bounded L3 through the exact logarithmic identity, then standard ESS continuation. This is a reformulation, not an estimate. Need new PDE control of the time and magnitude of positive excursions with no geometric restrictions. Earlier LOCK08/10 adverse controls remain mandatory. Global regularity UNKNOWN.

## 6. Actual local checks

The accompanying script executed locally to completion: Gaussian solenoidality, orthogonality, cross-pressure cancellation, heat scaling, angular first variation, exact Gaussian cubic/dissipation integrals and rational inequalities for 128 scales. No finite-separation field was integrated numerically; the separation/root existence argument is analytical and awaits independent review. The earlier exploratory radial Green quadratures of 48 azimuthal polynomial profiles found no positive P', but are not certified and are not used in the proof. Reproduce python research/challenges/ns_r3_vortex_lock16.py. Native CORE NOT_RUN, actual PDE trajectories NOT_RUN. PR-only reproducibility audit. Independent analytic review pending.
