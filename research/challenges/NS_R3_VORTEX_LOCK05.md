# NS R3 VORTEX-LOCK05 — signed secondary circulation and pressure quadrupole
Research-only successor to #236 exact head 31a31538460227172a5a4f1a2a4c2dd2e5f84515. Unforced whole-space incompressible NS, fixed nu>0, smooth sufficiently decaying initial field (Schwartz suffices). Fixed center at origin, normalized pressure. No claim of novelty or universal regularity.

## Exact restricted-class initial-time result
Take u0=f(r)(-y,x,0) for real smooth radial f with sufficient decay and smoothness at the origin. Put g=f^2, J(r)=integral_0^r s^4 g(s) ds, c=z/r, P2(c)=(3c^2-1)/2. This is solenoidal and has u_r=0 initially. Its advection is -g(x,y,0); the radial projection of Delta u0 is zero. Hence the normalized pressure Poisson source is Delta p=2g+r g'(1-c^2). Write p=p0(r)+p2(r)P2(c). The radial Poisson equations are
 p0''+2 p0'/r=2g+(2/3)r g', and
 p2''+2 p2'/r-6p2/r^2=-(2/3)r g'.
Regularity at the origin and decay at infinity select p0'=(2/3)r g and p2=-(2/3)J/r^3. The latter follows either by radial Green's formula with integration by parts or direct substitution with J'=r^4 g and uniqueness. Pressure is not an independent forcing.
At initial time the actual NS radial acceleration is
 partial_t u_r=|u_perp|^2/r-partial_r p= -2J/r^4 P2(c).
Thus radial velocity is regenerated immediately even when its initial value is exactly zero; at radii with J>0, inward near the rotation axis and outward near the equator. This is true for all viscosity values at the initial instant because the viscous radial component is zero for this class. For nontrivial f and a fixed ball enclosing some rotating fluid, eta from LOCK04 is positive at sufficiently small positive times; the initial radial-free condition alone is not an invariant gate.

The Bernoulli potential B=p+|u|^2/2 has angular coefficient
 B2=-(2/3)J/r^3-(1/3)r^2 g.
Hence B2<=0 and the coefficient Q2 of partial_t u_r is <=0. On each sphere define signed inward flux F_r=-integral_{S_r} B u_r dS. Initially F_r=0. Since u_r=0 and integral_{unit sphere}P2^2=4pi/5,
 F_r'(0)=-(4pi/5)r^2 B2 Q2 <=0,
 strictly negative for every r with J(r)>0. This flux is total Bernoulli energy transport, not pressure alone. For the weighted LOCK04 flux F=-integral B u_r/r^2 dx, integration over radii gives
 F'(0)=-(4pi/5)integral_0^infty B2 Q2 dr
       =-(8pi/3)integral_0^infty J(r)^2/r^7 dr <0
 for nonzero f.
Indeed B2 Q2=(4/3)J^2/r^7+(2/3)JJ'/r^6, and the total derivative (J^2/(3r^6))' integrates to zero at both endpoints. These differentiations are justified for short-time smooth decaying solutions (e.g. Schwartz initial data with normalized Poisson pressure and standard mild-solution decay); the Gaussian symbolic calculation is not a simulation. The same initial nonpositive sign holds for a radial nonincreasing smooth energy weight, since each initial spherical flux derivative has that sign. In particular for the fixed Newton weight, F is strictly negative for sufficiently small positive times, with interval length dependent on the full datum and nu. The sign is not claimed to persist. The restricted initial-class result holds under arbitrary NS scaling; no uniform duration in physical time or absolute minimum radius follows.

## Gaussian independent checks
For f=exp(-r^2), normalized pressure at the origin is -1/6 and Hessian p(0)=diag(4/5,4/5,2/5). Verify by angular Green integrals and independently by p=-integral_0^infty exp(s Delta)Delta p ds with Gaussian heat kernel. The initial radial acceleration near the origin divided by r equals (1-3c^2)/5+O(r^2). The proof preserves full Poisson pressure on R3. No Fourier truncation.

## Implication and unresolved dynamics
This refutes the notion that merely eta=0 is an absorbing state, and exhibits a genuine initial sign of negative feedback for this specific infinite-dimensional class. Secondary radial circulation is not equivalent to positive energy feeding; signed correlation matters. It does NOT prove that arbitrary flows approach this class, that radial fraction decays in time, that F' is negative away from this class, or that successive regeneration cycles cannot reverse its sign. NS evolution generates secondary flow and leaves the pure-swirl class. Need derive a bound on non-axisymmetric, poloidal and higher angular interactions relative to the signed margin, control their time evolution and cover arbitrary possible centers and scales. The conditional LOCK04 threshold remains unproved universally. No global proof.

## Evidence
Executed 18 SymPy assertion groups locally (13 for Gaussian identities, angular moments, and two independent Hessian calculations; 5 for arbitrary radial-profile equations and signed flux identity). Reproduce python research/challenges/ns_r3_vortex_lock05.py. Exact symbolic checks are not an independent analytic audit, native SAT solve, or full trajectory. No main/registry/scheduler changes, no new standalone campaign. Independent review and exact-head CI pending. universal_regularity=UNKNOWN.
