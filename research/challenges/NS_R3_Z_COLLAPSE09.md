# NS R3 Z-COLLAPSE09 — signed strain determinant bridge

Research-only sequel to #279 (dedicated CI 47562487759 success). Scope: unforced classical incompressible NS on R3, nu>0, smooth finite-energy H^s prefix with sufficient regularity for integration (e.g. H^s, s>5/2, higher in interior). No axisymmetry, physical cutoff or claim of unconditional global regularity. Main, native registry, proof memory and scheduler unchanged.

## 1. Exact signed determinant identity

Write A=grad u, S=(A+A^T)/2, W=(A-A^T)/2, omega=curl u, Z=||omega||_2^2. The trace-free matrix A obeys tr(A^3)=3 det A, and the integral of the gradient determinant vanishes (null Lagrangian/Piola identity for compact smooth fields, extended by approximation in W^{1,3}). The antisymmetric matrix W has W^2=(omega tensor omega-|omega|^2 I)/4, so
    tr(A^3)=3 det S+3 omega^T S omega/4.
Integration and the vorticity energy identity yield
    Z'/2+nu||grad omega||_2^2 = int omega^T S omega = -4 int det S.
This is established theory, not claimed novel: E. Miller, Arch. Rational Mech. Anal. 235 (2020) 99–139, DOI 10.1007/s00205-019-01419-z, arXiv:1710.05569; classical Betchov identity. For the stated H^s fields, u belongs to W^{1,3} by interpolation and regularity, justifying approximation. Fourier or integration by parts gives ||S||_2^2=Z/2, and ||partial_e S||_2^2=||partial_e omega||_2^2/2 for any spatially constant unit direction e.

For ordered eigenvalues lambda1<=lambda2<=lambda3, sum zero, define the effective positive strain potential
    m(S)=2 max(-det S,0)/|S|^2    if |S|>0, and zero otherwise.
Then the exact signed identity is
    Z'/2+nu||grad omega||_2^2+4 int (det S)_+ = 2 int m(S)|S|^2.
If lambda2<=0, m=0. If lambda2>0,
    m=lambda2*(1-2 lambda2^2/|S|^2)=lambda2*(1+r)/(1+r+r^2),
    r=lambda2/lambda3 in (0,1].
Thus 2lambda2/3<=m<=lambda2 on the positive region. Positive determinant is retained as a favorable term; it cannot be identified with local vorticity production (only the spatial integrals agree). In particular lambda2<=0 everywhere throughout a terminal interval implies nonincreasing enstrophy and continuation, even though individual local vortex stretching can be positive.

## 2. Axial bridge and hybrid criterion

Let e be a fixed unit direction (or measurable time-dependent, spatially constant direction). Put P=||grad_perp omega||_2^2, Q=||partial_e omega||_2^2. Define
    B_m,e = esssup_(y in e-perp) int_R m(S(y+ze,t)) dz,
    B_sigma,e = esssup_(y in e-perp) int_R sigma_+(y+ze,t) dz,
where sigma=omega^T S omega/|omega|^2 off its zero set and zero otherwise.
The vector-valued 1D H1 trace inequality along each line gives
    2 int m |S|^2 <= 2 B_m,e ||S||_2 ||partial_e S||_2
                    = B_m,e sqrt(ZQ).
Completing the square yields
    (log Z)' +2nu P/Z+8 int(det S)_+/Z <= B_m,e^2/(2nu).
The direct vorticity route from #278/279 gives the same inequality without the favorable determinant term, using B_sigma,e. Choose either route at each time and set B_eff=min(B_m,e,B_sigma,e); then
    (log Z)' +2nu P/Z <= B_eff^2/(2nu).
No assumption that either route is pointwise smaller than the other. The determinants and sigma cannot be equated pointwise. One may use the favorable term on times when the determinant route is chosen. Directions may vary in time but not in space within the line estimate. The essential supremum includes all components along a line, not just an identified core.

The anisotropic Sobolev/CZ estimate of #279, independently on the same solution, gives (log Z)'<=C nu^(-1/3) P^(2/3). The standard H1 blowup lower rate is Z>=c nu^(3/2)/sqrt(T-t) if T is finite maximal smooth time. Thus the proof of #279 applies with B_eff instead of B_sigma. In particular either of the following excludes a finite maximal T:
    (T-t)B_eff(t)^2<=nu a.e. on a terminal interval,
    (1/nu) int_(t0)^t B_eff(v)^2 dv <= L+2log(1+L)+C, L=log((T-t0)/(T-t)).
For clarity, the second claim follows by setting W=sqrt(T-t)Z/nu^(3/2), p=nu(T-t)P/Z, K=(T-t)B_eff^2/nu and A(L)=1/2 int_0^L(K-1). Then W>=c, (log W)'+2p<=A', (log W)'+1/2<=C(pW)^(2/3), derivatives in L. F=exp(-2int p) has int(-F')<=1, pW<=W(0)e^A(-F')/2. If A<=log(1+L)+C', Holder on a late interval bounds the integral of (pW)^(2/3) by C (1+L)(int_late -F')^(2/3); dividing by L and sending the late start to infinity contradicts the linear lower bound L/2+O(1). No universal upper bound on B_eff has been obtained.

## 3. Quantitative geometry of positive deformation

For lambda2>0, the factor (1+r)/(1+r+r^2) decreases on (0,1]. If lambda2>=delta lambda3 everywhere that lambda2>0, for some fixed 0<delta<=1 on the terminal interval, then m<=c_delta lambda2^+, c_delta=(1+delta)/(1+delta+delta^2). Let B_2,e be the corresponding axial line budget for lambda2^+. The critical sufficient threshold becomes
    (T-t) B_2,e^2/nu <= c_delta^(-2).
At equal positive eigenvalues, delta=1 and this constant is 9/4. This is a conditional improvement of the derived estimate, not the sharp physical threshold for NS or a claim that the eigenvalue ratio is necessarily bounded below. Alternatively, if each positive-m line support has total length <=h and m<=a, B_m,e<=a h, permitting direct tests of geometric feeding collapse. Such width is total occupied line length, not a local curvature width, material line, or selected connected component.

## 4. NEMESIS: a compressive axis is not loss of the strain bridge

At the center of a smooth compactly supported solenoidal initial velocity, prescribe A=S+W with S=diag(1,1,-2) and W the skew gradient of a rigid rotation about z (curl = 2 e_z) or about x (curl = 2 e_x). Explicitly take u=curl[chi(x)((A x) cross x)/3], with chi smooth compactly supported and equal to one on the unit ball. The curl of (A x) cross x is 3 A x since tr A=0. In that ball u=A x, S is as prescribed, lambda2=1, m=2/3. In the first rotation case sigma=-2 and the initial local vortex intensity decreases (diffusion vanishes there). In the second sigma=1 and it increases while the z direction compresses. Neither local statement determines the sign of the global enstrophy production. Scaling u_h=(a nu/h)u(x/h) gives E=O(a^2 nu^2 h), m=2 a nu/(3h^2) on B(0,h), and B_m,e>=4 a nu/(3h) for any e (centered line and nearby lines for essential supremum). Thus arbitrarily small spatial size and energy do not imply small B_m or loss of the second extensional direction at an initial slice. These are valid smooth data, NOT finite-time singular NS trajectories.

## 5. Exact reproducibility and open obligation

Local SymPy Gaussian moment checks on six Schwartz solenoidal velocity fields with nonzero enstrophy production verified int omega^T S omega = -4 int det S, after dividing both integrals by the same positive Gaussian normalization. Exact rational checks on 312 ordered nonzero trace-free integer eigenvalue triples and 199 balanced-ratio cases verified the signed identity and threshold constants. The workflow replays them. They are algebraic checks, not a theorem checker or time integration. Native CORE NOT_RUN, independent continuum review PENDING, universal regularity UNKNOWN. The next genuine proof obligation is to derive bounds for B_eff or a comparable cumulative quantity from full strain/pressure/vorticity dynamics on the SAME actual solution. No claim that collapse of one vortex forces that bound. No novelty or registry admission claim.
