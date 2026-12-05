# NS R3 VORTEX-LOCK22 — moving energy quantile and terminal-atom dissipation clock

Research-only successor to LOCK21 #256, exact head e4e543ca8741b9fcaddb7fff59ebc4efce70d1e7, arithmetic audit 47506784264 succeeded. Whole-space unforced incompressible R3, fixed nu>0, normalized Poisson pressure, smooth finite-energy solution on [t0,T), T finite, energy equality on compact smooth subintervals. Assume enough regularity and decay for the standard energy testing, e.g. smooth H^m prefix for sufficiently large m. No claim of literature novelty or universal regularity. Existing main, active registry, scheduled orchestrator and prior certificates unchanged.

## 1. Exact moving energy radius equation

Use fixed center a and radial C2 nonincreasing cutoff chi, equal to one for r<=1, zero for r>=2, with chi=1-10(r-1)^3+15(r-1)^4-6(r-1)^5 on 1<=r<=2. Define e=|u|^2/2, E=integral e, E_R(t)=integral chi(|x-a|/R)e, G_R=integral chi(|x-a|/R)|grad u|^2, G=||grad u||_2^2. The exact fixed-radius identity from full NS momentum is
 partial_t E_R=F_R-nu G_R,
 F_R=integral (e+p)u.grad chi_R+nu integral e Delta chi_R.
The pressure is not truncated. Define K_R=R partial_R E_R=integral [-r chi'(r)] e dx with r=|x-a|/R, so K_R>=0, supported on R<|x-a|<2R, and bounded by a constant times shell energy. For an energy level 0<m<E(t), E_R increases continuously from 0 to E(t) as R goes from 0 to infinity. The generalized inverse R_m(t)=inf{R:E_R(t)>=m} exists and satisfies E_Rm=m, including possible degeneracies. At a nondegenerate point K_Rm>0 the implicit function theorem gives a local C1 branch. For fixed m:
 -K_R R_m'/R_m = F_R-nu G_R.
For differentiable time-dependent level m(t) the right side is F_R-nu G_R-m'(t); for m(t)=alpha E(t) the additional term is +alpha nu G. This distinction matters. At a fixed energy level, a contracting radius must have F_R>nu G_R whenever K_R>0. Do NOT divide by K_R on a degenerate shell, and do not infer a quantitative lower bound on K_R from positive core energy. No moving center is assumed; a moving center requires an additional translation derivative. The theorem below uses fixed cutoffs and does not rely on differentiability of quantiles.

## 2. Terminal energy measure and pressure-aware transport length

Let E0=E(t0), H(t)=integral_t^T G(s) ds <=E0/nu, h=T-t. Then H decreases to zero. The ordinary energy law implies u in L-infinity_t L2 and grad u in L2_t L2. Define
 B(t)=integral_t^T [||u||_3^3 + nu ||u||_2 ||grad u||_2] ds.
By L3/2 Riesz boundedness, ||p||_(3/2)<=C||u||_3^2. Interpolation and homogeneous Sobolev give ||u||_3^3<=C E0^(3/4) G^(3/4). Consequently Holder in time yields
 B(t)<=C [E0^(3/4) h^(1/4) H^(3/4)+nu E0^(1/2) h^(1/2) H^(1/2)],
 B(t)->0.
For any center a and fixed R, integrate the pressure-aware flux bound
 |F_R|<=C/R [||u||_3^3 +nu ||u||_2||grad u||_2].
The viscous estimate uses integral e Delta chi_R=-integral grad e.grad chi_R, not a nonphysical bound on pressure gradients. This gives
 integral_t^T |F_R| ds<= C B(t)/R.
All constants universal for the specified cutoff and standard functional inequalities; no numerical constants optimized.

For any compact smooth scalar test phi, the derivative of integral phi e has absolute integrable bound on [t0,T): dissipation controlled by G, convective/pressure terms by ||u||3^3 and diffusive term by either E or nu sqrt(E G). Thus integral phi e has a limit. Uniform energy and density of compact smooth tests extend these limits to a positive functional on C0(R3), represented by a finite nonnegative Radon measure mathcal E_T with total mass <=E(T-). This establishes vague convergence (and weak-* convergence against C0), not necessarily conservation of mass at infinity. In particular E_R(T-)=integral chi_R d mathcal E_T exists by approximation. Energy measure literature: Leslie and Shvydkoy, The Energy Measure for the Euler and Navier-Stokes Equations, Arch. Rational Mech. Anal. 230 (2018), 459–492, DOI 10.1007/s00205-018-1250-4, arXiv:1705.04420. Their work studies energy concentration and sufficient conditions for energy equality. Our elementary tail calculation below is not claimed new relative to that literature.

## 3. Necessary clock for a positive terminal energy atom

Let m_a=mathcal E_T({a}). If m_a>0, E_R(T-)>=m_a for EVERY R>0 because chi_R(a)=1. Integrate the exact fixed-radius balance and use G_R>=0:
 E_R(s)>=E_R(T-)-C B(s)/R>=m_a-C B(t)/R for every t<=s<T.
This sign uses the full local energy identity; the dissipation is retained as a favorable nonnegative term in the backward lower bound. If B(t)=0, G=0 a.e. on the remaining interval, the L2 field is zero there and m_a=0, contrary to the premise. Thus choose R=2C B(t)/m_a>0, held FIXED on [t,T). Then E_R(s)>=m_a/2 on the entire tail. By Holder on B_(2R) and homogeneous Sobolev,
 E_R(s)<=C R^2 G(s).
Integrate over the tail and substitute R to obtain
 ** m_a^3 h <= C B(t)^2 H(t) **.
For any center, including m_a=0, this implies the dimensionally consistent bound
 ** m_a^3 <= C [E0^(3/2) H(t)^(5/2)/sqrt(h) + nu^2 E0 H(t)^2] **.
Here the square of the sum is bounded by twice the sum of squares. Under NS scaling lambda, each term of this last inequality scales as lambda^-3. Its constants do not depend on the center, atom mass, shape of the core or number of feed cycles.

If m_a>0, the second term tends to zero as t approaches T. For all sufficiently late t, the first must therefore be at least a constant times m_a^3, giving
 H(t)>=c m_a^(6/5) E0^(-3/5) h^(1/5).
In particular, the sufficient NO-ATOM condition is
 liminf_(t->T) H(t)^5/(T-t)=0.
It holds for every center simultaneously if this single global tail condition holds. More quantitatively sup_a m_a <= C E0^(1/2) [liminf H^5/h]^(1/6), understood as a trivial inequality if the liminf is infinite. This is a restriction on positive point masses of kinetic energy, not an unconditional regularity theorem or a proof that H has the indicated decay.

There is also a genuine quantile sandwich. For fixed 0<m<m_a, apply the previous backward bound with R=C B(t)/(m_a-m). Then for every t<=s<T,
 R_m(s)<= C B(t)/(m_a-m).
For the instantaneous radius, applying Sobolev to E_Rm(s)=m gives R_m(s)>=c sqrt(m/G(s)) when G(s)>0. Taking t=s yields two bounds, and the upper tends to zero. The normalized units of B are energy times length. In the conditional regime H(t)=O(h^(1/5)), B(t)=O(h^(2/5)) as h->0; hence the fixed-energy quantile is O(h^(2/5)). Do not assert an instantaneous lower or upper law for R_m' solely from these bounds.

## 4. Limits and adverse controls

The borderline scalar ledger H=h^(1/5), G=(1/5)h^(-4/5), R=h^(2/5) has finite integrated G, R^2 G=1/5 and H^5/h=1. It is compatible with the exponents just derived. This is NOT a velocity field or NS trajectory. LOCK18's compact contracting two-balance family has H comparable to h^(1/5), ell comparable to h^(2/5), positive terminal energy and fixed-energy radii comparable to ell for levels below its terminal energy. It is already ruled out by full momentum (nonzero exterior pressure quadrupole); exponent compatibility does not rehabilitate it. Neither the finite total H nor the new inequality alone proves no atoms.

Even NO ATOMS is not equivalent to global regularity. For example arbitrary scaled smooth compact solenoidal spatial profiles u_ell=ell^(-5/4) w(x/ell), in normalized units, have E comparable to ell^(1/2)->0 and ||u_ell||_3 comparable to ell^(-1/4)->infinity. This illustrates critical-norm concentration with vanishing kinetic energy. It is not a solution trajectory. A hypothetical singularity need not have an energy atom or an identifiable fixed positive-energy contracting core. Need control of critical concentration at vanishing energy scales, or a full-PDE estimate of the tail clock that also couples to the critical L3 gate. Do not equate excluding positive atoms with excluding all singularities.

## 5. Executed tests

Local Python/SymPy/Fraction check ran successfully. For six radial swirl profiles w=(1-r^2/9)_+^k(-y,x,0), k=4,...,9, compute E_R and K_R at R=1; calculate the actual initial kinetic-energy derivative from Laplacian of w (pressure/advection work vanishes at the azimuthal state). Independently integrate dissipation and viscous cutoff flux in two forms and verify exact local energy balance. All six have positive initial fixed-energy radius derivative at nu=1 (approx 4.1016, 6.0252, 8.6199, 12.1445, 16.9505, 23.5138); these are initial derivatives only. Verify moving-boundary term by independent spatial dilation of the profile at fixed cutoff: derivative 3 E_R-K_R, cancelling amplitude derivative -3E_R and moving-radius derivative K_R for an energy-preserving dilation. That dilation check is kinematic, not NS dynamics.

For each profile d=curl(z w), the initial-state inviscid flux first variation for w+lambda d is (8pi/5) integral_1^2 chi' r^3 f B2 dr, B2=-2J/(3r^3)-r^2 f^2/3, J=integral_0^r s^4 f^2 ds. Same radial Poisson and angular identities as LOCK21; compare independently integrated radial/polar momentum-work expression. All six exact positive. This implies inward transport is possible for sufficiently small positive perturbation, and at sufficiently large overall amplitude it can dominate the quadratic viscous terms instantaneously. Thus even the sign of the fixed-energy radius derivative is not universal. No explicit amplitude/perturbation threshold or finite-time trajectory certified. The compact polynomial profiles have finite smoothness at the support boundary; use smooth radial approximants, preserving strict signs by continuity, if requiring C-infinity data.

Also executed exact symbolic borderline integrals/exponents and 512 seeded rational clock and NS scaling fixtures. Local SHA256 41f8f230a28deb0d2f76650906d17d9523e345aefa1f4c3b86cf3c3bf3a68ca8; Git blob 4e4e4d9a7dec48cee866bae8cdea9dddcd693b9d. Reproduce python research/challenges/ns_r3_vortex_lock22.py. Finite tests are not independent mathematical proof verification, a fluid time integration or native CORE SAT. The continuum estimate is derived separately above and awaits independent analytic review. PR-only reproducibility audit. Universal regularity UNKNOWN; no main/registry/scheduler changes.
