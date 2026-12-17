# DRNAS YO-YO — material tidal pressure and separated-field renewal 02
17 December 2026. Prewrite HEAD ccadc15e73684fb03f4dcb65e1b18f41ecc1a424. Additive to ccadc15e and archive replay 02. Exact smooth-prefix identities and a separated-source bound, not a universal regularity proof or novelty claim.

Let u be a smooth decaying unforced incompressible R3 NS solution with finite initial energy E0=||u0||2²/2 and pressure defined by -Delta p=partial_i partial_j(u_i u_j), up to a time-dependent constant. For a bounded smooth material region V of constant volume m, c=mean_V x, v=u-mean_V u, z=x-c, K=1/2 int_V |v|², I=int_V |z|². Material transport gives c'=mean_V u and D_t z=v. The previous note derived K'=J_rel-D_phys. Its pressure term satisfies exactly
    J_p=-int_V v.grad p=-int_V v.(grad p(x)-grad p(c))
        =-int_V v.[int_0^1 Hess p(c+theta z)dtheta] z.
The path segment need not remain in V; pressure is a whole-space field. Spatially uniform acceleration does no internal work. All statements are Galilean invariant as identities for the actual pressure and region, although the following far-source estimate is in the finite-energy laboratory frame.

## 1. Exact far/near split and absolute cumulative control
At each time suppose V lies in B(c,r) and choose R>r. Let N(x)=1/(4pi|x|). Define
    p_far(x)=int_{|y-c|>=R} partial_i partial_j N(x-y) u_i(y)u_j(y) dy, p_near=p-p_far.
This is harmonic in B(c,R). A smooth radial split taking values in [0,1] and vanishing inside R gives the same bound. The split is by source location at that instant, not material membership, and p_near contains local and annular interactions. No independence of pressure terms from the velocity dynamics assumed.
The fourth derivative of 1/|x| is |x|^-5 times [105 n^4 -15 sum of six delta nn terms +3 sum of three delta delta terms]. Contract with any two unit vectors and u,u; absolute bound 204|u|²/|x|^5. Hence for x in B(c,r),
    ||Hess p_far(x)||op <= (51/pi) int_{|y-c|>=R} |u(y)|²/(|y-c|-r)^5 dy
                         <= (102/pi) E0/(R-r)^5.
Write A_far(t) for the first, sharper integral bound. Then
    |J_p,far| <= A_far sqrt(2 K I).
For fixed separation gap d>0, r bounded by rmax, I<=m rmax², K<=E0, and a finite time horizon T, the absolute cumulative far pressure work is bounded by (102/pi) E0 sqrt(2 E0 m) rmax T/d^5. The same bound with integral A_far sqrt(2KI) applies to any disjoint intervals. This is a separated-distance statement, not an upper bound uniform over shrinking gaps.
For R>=2r, dyadic shell energies E_j=1/2 int_{2^j R<=|y-c|<2^(j+1)R} |u|² give
    A_far <= (3264/pi) sum_{j>=0} E_j/(2^j R)^5.
These are conservative kernel constants, not sharp. Dimensions: A_far T^-2, sqrt(K I) L^5/T, J L^5/T^3. Kernel coefficient checked from 105+6*15+3*3=204. This controls direct separated tidal input only; remote dynamics also alter near fields, material geometry, and stresses. No total causal decoupling.

## 2. Signed shape coupling and memory
Define inertia tensor M=int_V z tensor z, symmetric cross moment L=int_V (v tensor z+z tensor v)/2. Exact material transport: M'=2L. At H=Hess p_far(c), Taylor expansion yields
    J_p,far = -1/2 H:M' + R_p,
    |R_p| <= (1/2) sup_{B(c,r)} ||nabla^3 p_far|| sqrt(2 K int_V |z|^4).
For separated smooth pressure sources the third derivative bound is finite by the fifth derivative Newton kernel, <= C E0/(R-r)^6. H is symmetric trace free (harmonic). Thus the leading signed work couples only to the changing deviatoric inertia M^dev, not isotropic inertia changes. In particular a time-constant H does no net leading-order work over a closed inertia cycle. When H is absolutely continuous (e.g. sufficiently smooth decaying data and smooth moving cutoff on a compact regular interval), integration by parts gives
    int_a^b J_p,far dt = -[H:M]/2 |_a^b + (1/2) int_a^b H':M dt + int_a^b R_p dt.
For M(b)=M(a), a constant H cancels the leading term; for variable H the relative phase/time history matters, and the remainder is retained. Neither H' nor the phase correlation is universally bounded here. The exact segment identity above avoids Taylor error when needed. A trace-free Hessian alone does not determine work sign: algebraically, with isotropic M and v=±H z, the leading work has opposite signs; these are kinematic local fields, not constructed full NS solutions.

## 3. Lifetime inequality with controlled separated input
Using the gradient-form balance of ccadc15e, K'<=-2nu lambda1 K+J_other+J_p,far, with lambda1 the Neumann Poincare eigenvalue of V, J_other the near pressure and gradient-form viscous boundary work. If J_other<=0 over an interval, then for K>0,
    (sqrt K)' <= -nu lambda1 sqrt K + A_far sqrt(I/2).
Integrating gives a conditional exponentially weighted memory bound for sqrt K. For a0>0 lower bound nu lambda1>=a0 and f0 upper bound A_far sqrt(I/2)<=f0, sqrt K(t)<=sqrt K(a)e^-a0(t-a)+(f0/a0)(1-e^-a0(t-a)). This is a comparison inequality, not an autonomous oscillator or a guaranteed damping sign. No bound on J_other or uniform lambda1 obtained. A fixed material region cannot shrink its volume; scale-dependent cores require a family of regions or moving nonmaterial windows with correct transport terms.

## Operational
Actual HEAD and recent Actions checked; latest 49915322266 unchanged; no new archive, DNS, evolved grid/dt or workflow dispatch. Search for material tidal pressure returned no match (not exhaustive). New result is analytic cancellation of uniform pressure acceleration, separated-source tidal bound, signed inertia-cycle identity and conditional lifetime estimate. Next priority: evaluate H:M' and remainder independently on actual material region histories from saved fields, then attack near pressure/viscous signed renewal. Global R3 OPEN.
