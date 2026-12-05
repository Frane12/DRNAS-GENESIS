# NS R3 VORTEX-LOCK08 — radial-free pressure recharge beyond rigid-shell rotation

Research-only successor to #239 exact head c24ff96299a81496ee9da50dd7b6a522985d3394. References #238, #237, #236, #235 and GRAND #153. Whole-space unforced incompressible NS, fixed nu>0, normalized pressure, fixed center translated to zero. No global proof, no literature novelty claim.

## Exact pressure phase identity for all smooth sphere-tangent states
Let v be a sufficiently smooth decaying solenoidal field with x.v=0. Write e=|v|^2/2, p the normalized Poisson pressure, B=p+e, and tilde quantities for the deviation from their sphere mean. Let F(u)=-integral B[u] u_r/r^2 dx. At v, F(v)=0. The radial part of the full instantaneous NS vector field G(v) is 2e/r-p_r, because (v.grad)v_r=0 and x.Delta v=Delta(x.v)-2 div v=0. Its angular average is zero by incompressibility. Hence
 F'_v=dF(v)[G(v)]=-integral (p_tilde+e_tilde)(2e_tilde/r-partial_r p_tilde) dr dOmega.
Integrating the p_tilde p_tilde_r term and the e_tilde p_tilde_r term by parts gives
 F'_v=-2 A_e-C_e,
 A_e=integral e_tilde^2 dr dOmega/r,
 C_e=integral p_tilde (r partial_r e_tilde+2 e_tilde) dr dOmega/r.
Boundary terms vanish for smooth localized v and normalized pressure, because angular fluctuations vanish at zero and at infinity. This is a signed pressure phase identity, not a proof of negativity. If A_e>0, Theta=-C_e/(2 A_e); the threshold Theta=1 is exact for this instantaneous class. The rotational margin from LOCK06 is a special class, not a universal bound for all sphere-tangent velocities. If A_e=0, C_e=0 and the derivative is zero; do not divide by zero.

## Exact counterexample: even zero radial velocity and zero LOCK07 projection do not prevent positive recharge
Take r=|x|, z=x_3 and v=(-y,x,0) f(r) h(z), with f=(1-r^2)_+^4 and h odd. These C3 compact prototype fields are solenoidal, sphere-tangent and even under x -> -x. Thus the shellwise rigid-rotation projection a(r)=3/(8pi r) integral n cross v(r n) dOmega is exactly zero. In cylindrical coordinates the advection is -rho f^2 h^2 e_rho, and normalized pressure solves
 Delta p=[2g+r(1-c^2) g'] h(rc)^2, g=f^2, c=z/r.
 The energy is e=r^2(1-c^2)g h(rc)^2/2. For each even Legendre degree l>0, the radial pressure coefficient is the full Green solution
 p_l(r)=-1/(2l+1)[r^(-l-1) integral_0^r q_l(s)s^(l+2) ds+r^l integral_r^infinity q_l(s)s^(1-l) ds].
The exact angular sum for F'_v/pi is -sum_l 4/(2l+1) integral_0^infinity (p_l+e_l)(2e_l/r-p_l') dr. The l=0 contribution is zero by div v. Evaluate with the interior polynomial source and exterior harmonic tail; no pressure cutoff. The finitely many degrees are exact for the polynomial inputs, not an approximation or an assumed finite spectrum of NS solutions.
Two rational controls:
 h=z: F'_v/pi=-57552811307/288286950817490625 <0.
 h=z+20z^5: F'_v/pi=44711157214062813073352741609/214480639366748426392410502190503125 >0.
The two sign results were computed locally by separate exact methods: direct spherical Green polynomials (including exterior pressure terms) and rational moment integration using cancellation of the pressure-only boundary terms. Every contributing angular degree matched. The uploaded script combines the two methods for reproducibility. The first prototype has a genuine negative recharge even though LOCK07 A_rot=0, while the second has positive recharge even though initial F=0 and A_rot=0.
Smooth admissible counterexamples follow, not merely C3 fields: approximate the radial cutoff by C-infinity radial cutoffs with common compact support converging in C^2, preserving the odd h, divergence, spherical tangency and zero rigid-rotation projection. The pressure source -tr(grad v)^2 then converges uniformly with common bounded support; Newton potential and its first derivative converge uniformly on that support by local integrability of the kernels. The integrated identity for F'_v with compactly supported e_tilde is continuous under this approximation; near zero the velocity is O(r^2), and uniform estimates suffice to integrate the displayed weights. Strict signs persist for sufficiently close smooth approximants, which admit classical local NS evolution. No explicit smoothing radius certified, no claims of a later singularity. Positive F' does not mean M'>0 at initial time; M'(0)=-nu D at these fields.

## Consequences for continuation
A universal theorem must cover BOTH signs when rigid rotation vanishes. In particular zero radial speed is not an absorbing state and the previous rotational tradeoff does not control all possible angular deformation. For general u compare with any admissible smooth sphere-tangent v at the same time and put d=u-v. The trilinear telescoping bound from LOCK06 applies to any such v with the stated weighted norms, not only the rigid-shell projection. It gives F'(u)<=-2 A_e-C_e+R(u,v), where R is the explicit nonnegative deformation remainder in #238. This is conditional on the norm/decay premises; no estimate on R is supplied by the initial data alone. If for a fixed center and candidate finite terminal T,
 (1/nu^2) integral_t0^T (T-t) [R-2 A_e-C_e]_+ dt <infinity,
 then weighted energy balance and the one-point gradient epsilon criterion give local regularity under the suitability assumptions in LOCK06. This is a sufficient criterion only. The new signed identity makes the missing pressure phase term explicit even for angular profiles invisible to LOCK07. It is not necessarily weaker than previous criteria on all trajectories.
Next attack: bound the positive temporal pressure phase excess and full comparison error, rather than assuming any singular profile becomes rigid-shell rotation. Need all admissible centers and exclusion of spatial escape for global continuation. No proof promotion or native decision.

## Verification
Local Python exact rational and SymPy calculations executed for the two controls; 2+6 angular coefficients matched across two methods; pressure radial ODE, value and derivative at r=1 checked for each coefficient in direct replay. PR-only reproducibility CI. No full NS trajectory, no native CORE decision, no independent analytic review. Main, active registry, scheduled orchestrator and prior certificates unchanged. Universal regularity UNKNOWN.
