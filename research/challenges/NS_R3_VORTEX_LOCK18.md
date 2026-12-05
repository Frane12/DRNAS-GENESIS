# NS R3 VORTEX-LOCK18 — phase-weighted duty cycle and two-balance obstruction

Research-only successor to LOCK17 #252, exact head 4faad0db2ccda1b4e33be75cea130abeedd64aa9, audit 47503967535 succeeded. Unforced incompressible R3, constant nu>0, smooth finite-energy prefix with normalized pressure, usual strong continuation assumptions. No universal theorem or literature novelty claimed. No main, registry, scheduler, prior certificate or proof-memory changes.

## 1. Phase-conditioned directional activity

Use LOCK17 notation: m=|u|, W=int m^3, D=int m(|grad u|^2+|grad m|^2), G=||grad u||_2^2, H(t)=int_t^T G, H0=H(t0)>0. g=(u/m).grad m on m>0, zero otherwise. For fixed ell0>0 and 0<gamma<1, L^2=(G/ell0)(H0/H)^gamma where positive. G_hi=int_{m>L/2}|grad m|^2, p_hi=R_i R_j(u_i u_j 1_{m>L}), P_hi=int m p_hi g. I={t:P_hi>nu D/2}. Degenerate G=0 (or H=0 on the remaining interval) contributes no activity.

Pressure source may additionally be made trace-free: the isotropic part of u tensor u 1_{m>L} contributes -(1/3)m^2 1_{m>L} to normalized pressure, a function only of speed, whose integrated pressure work is zero. This statement does not mean the gradient of that pressure component is zero.

In the Hilbert space L2(m^2 dx on m>0), project p_hi onto the closed span of smooth compactly supported functions phi(m) on (0,infinity), and let b be the residual. It belongs to this space because ||m p_hi||_2<=||m||_6||p_hi||_3. The test g/m belongs to the space and is orthogonal to the projected subspace: int phi(m) m g=int u.grad Phi(m)=0 by solenoidality, where Phi'=phi and Phi(0)=0. Compact support in speed gives |u Phi(m)|<=C |u|^2 and the weighted L2 pairing extends by density. Thus P_hi=int m b g exactly. Let
 eta=||m b||_2/||m p_hi||_2,
 chi=P_hi/(||m b||_2||g||_2),
 rho=||g||_2^2/G,
 Xi=eta chi_+ sqrt(rho).
Use zero conventions whenever a denominator vanishes. All three factors are in [0,1] except signed chi in [-1,1]. Xi is dimensionless. The product also equals (P_hi)_+/(||m p_hi||_2 sqrt(G)) where defined; we need not differentiate the projection.

By L3 Riesz boundedness, Sobolev on (m-L/2)_+ and ordinary Sobolev, ||m p_hi||_2<=C G_hi sqrt(G). Consequently
 (P_hi)_+ <= C Xi G_hi G.
This refines the LOCK17 magnitude-only estimate. It is an upper bound, not an evolution law for Xi. Since D >= (L/2) G_hi, on I necessarily G_hi>0 and Xi>0, with
 G >= c nu L/Xi,
 G >= c' nu^2/ell0 * (H0/H)^gamma / Xi^2.
Integrate the last inequality using H'=-G:
 int_{I intersect (t,T)} Xi(s)^(-2) ds <= C ell0 H(t)^(1+gamma)/(nu^2 H0^gamma (1+gamma)).
In particular for 0<epsilon<=1 the duration of late active times with Xi<=epsilon is bounded by epsilon^2 times the displayed right side. This is stronger than unweighted duty, and accounts for arbitrarily many renewal episodes. Constants are finite universal inequality constants, not measured numbers. All statements apply to any smooth solution on the prefix, not to an arbitrary field without the energy identity.

## 2. Remaining signed critical growth budget

LOCK17 controls low-source work by (nu/4)D+C L^2 W/nu. Integrating the cubic log identity yields a sufficient gate
 int_I Xi G_hi G/(nu^3+W) dt < infinity.
Indeed the low-source logarithmic contribution is integrable since int L^2 dt <= H0/(ell0(1-gamma)); the remaining positive excess supported on I is bounded by the displayed integrand times C. Finite gate gives bounded L3 on every finite terminal prefix, hence continuation by the Escauriaza-Seregin-Sverak endpoint theorem (2003), doi:10.1070/RM2003v058n02ABEH000609. Reparametrize with s=log(H0/H), ds/dt=G/H (a.e. wherever H,G>0). The gate becomes
 int_{s(I)} Xi * [H G_hi/(nu^3+W)] ds < infinity.
Both factors in the product are dimensionless. For example an O((1+s)^(-1-epsilon)) upper bound for the product on active times suffices. The exact signed excess remains weaker; do not assume decay of Xi or boundedness of H G_hi/(nu^3+W). At a singular time the gate must diverge. Small duration and even its weighted strengthening alone do not control power.

## 3. Stronger adverse control: realizable spatial fields matching BOTH norm balances

Use a nonzero smooth compact solenoidal profile w with P_w>0 and anisotropic stress. Existence follows from LOCK15: its Gaussian swirl plus a sufficiently small positive poloidal perturbation has P(eps)=eps*pi^2/256+o(eps), while anisotropic stress persists from the unperturbed swirl (zero axial velocity, positive transverse stress). Cut off the vector potentials smoothly and take curls; convergence in Schwartz norms preserves strict pressure-work sign by the L2 pressure pairing and stress anisotropy by L2 convergence. No explicit cutoff radius certified. We independently replay the angular integral and radial constant in the script, not the full pressure computation or compact sign certificate.

Use E_w=||w||_2^2/2, W_w=||w||_3^3, G_w=||grad w||_2^2, D_w=int |w|(|grad w|^2+|grad|w||^2), P_w=int p[w] w.grad|w|, all positive. For positive dimensionless amplitude k and length ell define
 u(t,x)=(nu k(t)/ell(t)) w(x/ell(t)), p(t,x)=(nu k/ell)^2 p[w](x/ell).
The full normalized pressure Poisson equation holds exactly. By change of variables
 E=nu^2 k^2 ell E_w, G=nu^2 k^2 G_w/ell,
 W=nu^3 k^3 W_w, D=nu^3 k^3 D_w/ell^2, P=nu^4 k^4 P_w/ell^2.
Put c=P_w/W_w, d=D_w/W_w, a=G_w/E_w, all >0. Introduce diffusion time sigma by d sigma/dt=nu/ell^2. Choose k0>d/c, ell0>0. Solve
 dk/dsigma=k(c k-d), d log ell/dsigma=-a-2(c k-d).
Then E'=-nu G and W'=3(P-nu D) hold SIMULTANEOUSLY, with the actual spatial pressure and dissipation functionals, not freely assigned scalar power. Put q=1/k, q_sigma=d q-c. Exact solution:
 q=c/d+(q0-c/d)exp(d sigma),
 ell=ell0 (q/q0)^2 exp(-a sigma),
 E=E0 exp(-a sigma).
At sigma*=d^-1 log[c/(c-d q0)] finite, q decreases to zero. Physical T=int_0^sigma* ell^2/nu d sigma is finite. E(T-)>0, W diverges, while int G finite. Here T is only the terminal time of this constructed family. It is NOT a Navier-Stokes solution.

In q->0 coordinates H=(E-E(T-))/nu is comparable to q, ell comparable to q^2, T-t comparable to q^5. The scaling exponents in H are velocity amplitude -3, W -3, G -4, D -7, P -8. Hence W~(T-t)^(-3/5), pressure power outgrows losses, and G~(T-t)^(-4/5) remains time-integrable. Adaptive L~q^(-2-gamma/2) so L/(nu k/ell)->0 for all 0<gamma<1. In seed coordinates p_hi converges to p[w] in the required L3 spaces by dominated convergence of the source and Riesz boundedness. Thus P_hi/P->1, G_hi/G tends to int |grad |w||^2/G_w>0 (the compact nonzero speed cannot be constant), and Xi tends to a strictly positive constant by its direct ratio formula and P_w>0. Active times contain a final interval, with remaining duration O(H^5), faster decay than the duty bound. Nevertheless the phase-weighted gate diverges logarithmically in H: G_hi G/(nu^3+W) dt is comparable to dq/q. Even the exact two balances and actual pressure Poisson, plus the phase-weighted duty and spatial functional estimates, cannot exclude this mechanism. There is NO assertion that the family satisfies the local energy law, momentum, or suitable weak solution assumptions. It is not a blowup counterexample to NS.

Where full momentum fails: anisotropic integrated stress of w gives a nonzero exterior pressure quadrupole (leading kernel contraction (3 n tensor n-I):int w tensor w divided by 4pi r^3). Outside the shrinking support the velocity and its time derivative, advection and Laplacian vanish, while grad p cannot vanish identically in the exterior. Thus full unforced momentum is incompatible with this entire construction. This explicit obstruction is stronger than the LOCK17 scalar ledger: the two global balances now hold for a family of actual admissible spatial profiles. Its energy remains positive, but the concentrated profiles converge weakly to zero in L2, so it is not an example of a genuine terminal NS trace. No claim that all possible singular trajectories have this form or are spatially compact. Need a dynamical bound exploiting full momentum and geometric/pressure phase, not another rearrangement of the two balances.

## 4. Executed evidence and next gate

Local Python/SymPy/Fraction run actually executed in this turn. Exact replay of the seed angular integral and radial constant; 512 rational chain-rule cases for both norm balances, positive terminal energy and positive net work (abstract positive profile constants, not fitted spatial profiles); 15 rational gamma tests and asymptotic exponent identities; exact normalized abstract example with c=d=a=nu=ell0=1, q0=1/2, physical T=24 log(2)-33/2>0. This numeric example illustrates only the scalar ODE, not an actual profile with all constants equal. Source SHA256 32dfc817e976a2397893e20f511a1c7ed75c9f6546380abdad5af2ab78ecf425, git blob c9e4f79e9c0dfea0773755d5ca9714fd5129a601. Reproduce python research/challenges/ns_r3_vortex_lock18.py. Tests are algebraic checks, not independent review of analytic pressure estimates or PDE trajectory. Native CORE NOT_RUN. PR-only reproducibility audit. Global regularity UNKNOWN. Next: seek a constraint on shape-changing regeneration from full momentum that prevents sustained Xi and increasing H G_hi/(nu^3+W); retain the new two-balance countercontrol. Independent analytic review pending.
