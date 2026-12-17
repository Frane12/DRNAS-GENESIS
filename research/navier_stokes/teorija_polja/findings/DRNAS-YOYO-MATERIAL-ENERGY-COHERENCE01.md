# DRNAS YO-YO — material energy and coherence 01
17 Dec 2026. Prewrite HEAD 7ebc97ef67011639cd22ebd62da4a55053da9b75. Follows archive replay 02 and main priority. Exact identities for smooth unforced incompressible NS, with periodic exact heat controls. No bibliographic novelty claim; no new DNS or R3 global proof.

## 1. Material region, translational energy and actual exchange
Let V(t) be the image of a bounded connected smooth material region under a smooth flow, volume v constant. Write <f>=v^-1 int_V f, m=<u>, K=1/2 int_V |u-m|², S=sym grad u, T=-pI+2nu S (density normalized). Reynolds and div u=0 give
    v m' = int_boundary T n,
    K' = J_rel - D_phys,
    J_rel=int_boundary (u-m).T n, D_phys=2nu int_V |S|²>=0.
The derivation subtracts the derivative of v|m|²/2 from the absolute kinetic energy budget. K is Galilean invariant, not purely rotational energy. For absolute region energy K_abs=K+v|m|²/2, boundary work J_abs=int_boundary u.T n=J_rel+v m.m'. On the complement the absolute boundary work has opposite sign; relative budgets using different means do NOT cancel in general. No double accounting. Pressure part of J_rel invariant under constant pressure gauge because int_boundary (u-m).n=0. Material boundary is not a fixed Eulerian Gaussian window.

Equivalent gradient form, useful for lifetime estimates:
    K'=J_grad-nu int_V |grad u|²,
    J_grad=int_boundary (u-m).(-p I+nu grad u)n.
The two flux conventions differ: J_rel-J_grad=nu int_V [2|S|²-|grad u|²], so both balances give the same K'. Do not label grad-form boundary work as the actual symmetric stress traction. On connected Lipschitz V(t), let lambda1(t)>0 be the first nonzero scalar Neumann Laplacian eigenvalue (Poincare). Then
    K'<=J_grad-2nu lambda1(t) K,
    K(t)<=K(a) exp(-2nu int_a^t lambda1)+int_a^t exp(-2nu int_r^t lambda1) J_grad(r) dr.
For K>0, log(K(b)/K(a))<=int_a^b J_grad/K-2nu int_a^b lambda1. Each completed return K(b)=K(a)>0 requires int_a^b J_grad/K>=2nu int_a^b lambda1. This is a conditional energy-lifetime/renewal price, not a universal flux bound. If J_grad<=0 and integral lambda1 diverges, K tends to zero; uniform lambda1 yields exponential decay. Volume preservation alone gives no positive uniform lambda1 lower bound for arbitrary elongated or dumbbell regions. A conditional lower bound from material map X is lambda1(t)>=lambda1(a)/||grad_X0 X(t)||_infty² by volume preservation and Poincare pullback. This is not a closure of the deformation or global regularity problem. Symmetric-stress dissipation cannot simply replace grad dissipation in the same Poincare step (rigid rotation).

## 2. Material vortex coherence ledger
Define omega=curl u, A=grad u, b=<omega>, M=<|omega|²>, C=|b|²/M (M>0). Exact by material transport:
    b'=<A omega>+(nu/v) int_boundary partial_n omega,
    M'/2=<omega.S omega>-nu<|grad omega|²>+(nu/v) int_boundary omega.partial_n omega.
Thus C'=(2/M)[ b.b' - C M'/2 ].
Let Vomega=M-|b|². Its exact equation is
    Vomega'/2=< (omega-b).A omega >-nu<|grad omega|²>+(nu/v) int_boundary (omega-b).partial_n omega.
None of these has a universal sign. The volumetric viscosity reduces variance if boundary flux vanishes, but stretch and boundary terms can restore it. C combines amplitude heterogeneity with directional cancellation, not solely angle. Write w=|omega|, a=<w>, xi=omega/w on w>0. For a>0 define
    C_dir=|b|²/a², C_amp=a²/M, C=C_dir C_amp.
Both in [0,1] by triangle and Cauchy. Direction measure is one when nonzero vorticity points in one common oriented direction, irrespective of variable amplitude. Pairwise identity
    1-C_dir = < < w(x)w(y)[1-xi(x).xi(y)] >_x >_y / a²
holds exactly with zero weight at zeros. On a nonvanishing smooth w region,
    a'=<w xi.S xi>-nu<w|grad xi|²>+(nu/v) int_boundary partial_n w.
Also D_t xi=(I-xi tensor xi)(A xi+nu Delta omega/w). Hence at a>0 and nonzero w throughout the region, derivative C_dir'=2 b.b'/a²-2 C_dir a'/a. The general w-zero case needs regularized norms and care with zero sets. Pressure acts indirectly via the evolving velocity gradient, not explicitly in curl equation; no direct sign link between J_rel and C_dir'. These are distinct observables, not additional energy budgets.

## 3. Exact adverse controls (periodic, no numerical PDE)
On (2pi T)^3, u=(exp(-nu t) sin y,0,0), pressure constant, is an exact smooth NS heat shear. The slab y in [pi/4,pi/2] is a material region because u_y=0. Per unit transverse area, put A0=exp(-nu t). Absolute core kinetic energy K_abs=A0²(pi/16+1/8), physical dissipation D=nu A0²(pi/8-1/4), outward traction power F=nu A0²/2>0. K_abs'=-2nu K_abs=-F-D exactly. Yet omega=-A0 cos y e_z is aligned everywhere except zero-weight endpoint, so C_dir=1 for all time and C_amp constant. This is an exact example of energy transfer outward and viscosity with no directional decoherence; not a localized R3 vortex or counterexample to regularity. Also J_rel and J_abs differ because the region mean speed changes.

A second exact shear on material slab [-pi/2,pi/2] has vorticity omega=e^-nu t (cos y+r(t)cos 2y)e_z, r(t)=b0 exp(-3nu t), realized by u=(-e^-nu t sin y-(b0/2)e^-4nu t sin 2y,0,0). Then C=(4/pi²)/(1/2+4r/(3pi)+r²/2) and C'=3nu(4/pi²) r(r+4/(3pi))/(1/2+4r/(3pi)+r²/2)^2. At b0=+1/4 this derivative positive, at -1/4 negative. For negative b0 in [-1/4,0), omega has one sign throughout slab, so C_dir=1 and changing C reflects amplitude heterogeneity only. Thus viscosity does not force any universal sign of normalized coherence. JS evaluated the exact formula at nu=.1: C=.6358870935, C'=.05046462939 for +.25; C=.9532820793, C'=-.02933075076 for -.25; first slab energy residual -5.21e-18 from floating evaluation. Algebraic identities above are exact; JS check is not DNS or interval certification.

## 4. Next
Actual HEAD and recent Actions checked; latest 49915322266 unchanged. No raw fields or new archives accessed in this step; no workflow dispatched. For DECAY02 and RECHARGE08, material regions must be tracked by same flow, with boundary quadrature, mean-motion correction, symmetric traction and grad-form conversion checked independently, and amplitude vs directional coherence separately evaluated. A longer record alone does not establish a universal lifetime. Need actual signed renewal estimates across scales and evolving region geometry. R3 global regularity OPEN.
