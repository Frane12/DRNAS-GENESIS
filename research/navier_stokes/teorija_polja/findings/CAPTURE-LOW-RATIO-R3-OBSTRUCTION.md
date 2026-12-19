# P0 / CAPTURE18 — fixed-energy R3 obstruction to instantaneous recovery
18 December 2026. Addendum to existing draft PR #441. Status: analytic proof candidate with two exact symbolic checks of periodic algebra; independent NHC review pending; no claim of singularity or global regularity. Main baseline 081949dd6be125285278a02eb17361e3816ca9c1. CAPTURE18 source 291360cf07cbe6d59c6708fd49eaa65df42da2a6, low_ratio.py blob ca11df28284821fae081e39dc071019d164c06ae; run 50290577902, job 155119433320. Uses the existing fixed-energy curl-cutoff approach from ENERGY-FEEDBACK-OBSTRUCTION68 but a different target (relative recovery rather than energy-only growth).

## Result and proof
On a smooth finite-energy unforced R3 prefix set E=||u||²/2, Z=||curl u||²/2, X=||Delta u||², P=int omega^T S omega, D=nu X. E'=-2nu Z, Z'=P-D. Here rho=D/P when P>0, not the RAW08 fixed filter parameter. For every E0>0, nu>0, epsilon>0, there are compactly supported smooth solenoidal data with E=E0, 0<rho(0)<min(epsilon,1), Z'(0)>0, D'(0)>0, and rho'(0)<0. The sign persists for a short local smooth interval. Hence even increasing actual dissipation does not force instantaneous ratio recovery, at arbitrarily small rho and fixed energy. This does not disprove a time-integrated, fixed-initial-data recurrence bound.

1. Periodic seed on [0,2pi]^3: v=(a sin y,0,a(sin x-cos x sin y)), a>0. All displayed periodic integrals in this paragraph are spatial means. The advection G=-(v·grad)v=(0,0,-v1 partial_x v3) is divergence-free and zero mean, hence no pressure gradient. Exact full tensor trigonometric integration gives E=5a²/8, Z=3a²/4, P=a³/4, X=2a²; P'=a³(5a/16-nu), X'=3a²(a-4nu)/2. Thus rho=8nu/a, (log rho)'=nu-a/2, rho'=-4nu+8nu²/a. For the inviscid tangent G alone, X'/X=3a/4>0 and P'/P=5a/4>0, difference -a/2<0. Both the reduced invariant equations and independent direct 3D tensor contraction were integrated symbolically locally.

2. Transfer only the instantaneous strict inequalities to R3, not the T3 evolution. Set a=1; v and G have smooth bounded periodic vector potentials A and B by zero-mean solenoidal Fourier inversion. Choose R=2pi N, smooth chi_R=1 on [-R,R]^3, supported in [-R-1,R+1]^3, with derivatives of all fixed orders uniformly bounded. w_R=curl(chi_R A) is smooth compactly supported and divergence-free, equal to v in the interior. All fixed derivatives of w_R bounded uniformly. The boundary layer volume is O(R²); for every fixed k, ||w_R-chi_R v||_{H^k}=O(R). Similarly ||-(w_R·grad)w_R-chi_R G||_{H²}=O(R), and ||curl(chi_R B)-chi_R G||_{H²}=O(R). The whole-space Leray projector is a contraction in H² and fixes curl(chi_R B). Therefore for the actual Euler tangent f_R=-Leray((w_R·grad)w_R), ||f_R-chi_R G||_{H²}=O(R). Also ||Delta w_R-chi_R Delta v||_{H²}=O(R). This includes the nonlocal pressure correction, rather than assuming it vanishes after localization.

   For any tangent f define DP[w]f=int (2 curl(f)^T S(w) omega(w)+omega(w)^T sym(grad f) omega(w)), DX[w]f=2 int Delta w · Delta f. In the cube the periodic integrals are exact multiples of the period average. Outside it the bounded seed/cutoff products contribute O(R²); replacing chi_R G by f_R contributes O(R)*O(R^(3/2)) by Cauchy-Schwarz, since the coefficients are bounded and supported in the cube plus shell. After dividing by (2R)^3 the derivative error is O(R^-1/2), tending to zero. Similarly E,Z,P,X divided by cube volume converge to periodic means. Consequently some fixed finite R gives P>0, X>0, DX[w_R]f_R>0, DP[w_R]f_R>0 and Delta_E=(DX f_R)/X-(DP f_R)/P<0. Multiplying this w_R by a fixed positive scalar to obtain E0 preserves all these strict signs (the rate difference scales by that scalar). Call the normalized field w.

3. Fixed-energy concentration, not ordinary NS symmetry: u_k(x)=k^(3/2) w(kx), k>0. E=E0 exactly, Z=k² Z_w, X=k^4 X_w, P=k^(9/2)P_w, rho=nu X_w/P_w * k^-1/2. Leray commutes with spatial dilation; the nonlinear tangent scales as k^4 and the viscous tangent as nu k^(7/2). At t=0, (log rho)'=k^(5/2) Delta_E+nu k² Delta_V, where Delta_V=(DX[w]Delta w)/X_w-(DP[w]Delta w)/P_w is fixed finite. The same homogeneity gives D'/D=k^(5/2) (DX[w]f_w)/X_w+nu k² (DX[w]Delta w)/X_w. For large finite k the asserted inequalities follow; in fact (log rho)' tends to minus infinity. Local smooth NS existence and continuity of all quantities give a nonempty interval. No uniform lower length of that interval, no counterexample to regularity, no statement about arbitrarily many records along one solution. Units: rho dimensionless, log-rates inverse time, P and D same units (enstrophy/time); k is a dimensionless spatial dilation.

## Exact reproducibility (Python/SymPy; executed locally)
```python
import sympy as s
x,y,z=s.symbols('x y z',real=True)
a,nu=s.symbols('a nu',positive=True)
xyz=(x,y,z)
v=s.Matrix([a*s.sin(y),0,a*(s.sin(x)-s.cos(x)*s.sin(y))])
A=v.jacobian(xyz); G=-A*v
lap=lambda v:v.applyfunc(lambda f:sum(s.diff(f,q,2) for q in xyz))
F=G+nu*lap(v)
assert s.simplify(sum(s.diff(G[i],xyz[i]) for i in range(3)))==0
curl=lambda v:s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
S=(A+A.T)/2; w=curl(v); wt=curl(F)
St=(F.jacobian(xyz)+F.jacobian(xyz).T)/2
mean=lambda f:s.simplify(s.integrate(s.integrate(s.expand(f),(x,0,2*s.pi)),(y,0,2*s.pi))/(4*s.pi**2))
P=mean(w.dot(S*w)); Pd=mean(2*wt.dot(S*w)+w.dot(St*w))
X=mean(lap(v).dot(lap(v))); Xd=mean(2*lap(v).dot(lap(F)))
assert s.simplify(P-a**3/4)==0
assert s.simplify(Pd-a**3*(5*a/16-nu))==0
assert s.simplify(X-2*a*a)==0
assert s.simplify(Xd-3*a*a*(a-4*nu)/2)==0
```
Symbolic equalities, not interval PDE certification; R3 localization proof above is analytic and was not numerically simulated.

## Archive checkpoint and negative controls
CAPTURE17 run 50287481376 job 155108961171: 12 logged replay histories, 45 sqrt(2)-record windows (not 45 independent trajectories), 6 screen pass/39 fail, max whole-history sampled logZ integration error 8.7752147e-6. Mixed N48/64 critical fraction 10.7402%/8.2052%; screen failure means unresolved, not contradiction. CAPTURE18 11 replay histories: 545 active low-ratio nodes, 324 negative full drift, 200 full/Galerkin sign mismatches; 194 pass projection-only defect screen, 103 of them negative full drift, remaining 351 nodes not passing screen. Max algebraic drift reconstruction defect 4.9407894e-13, not trajectory error. Fresh invariant-class runs (not arbitrary 3D DNS) rho0=1/8, nu=1/16, N64 dt=.0025 vs N128 dt=.00125: min rho .1190561966/.1190537096, Zmax30.72321592/30.72327251, first decay .8988498621/.8988495875. Fine path logZ quadrature error 5.8466081e-7; critical band contributes 2.19885% of positive logZ growth, low ratio dominates. Grid and dt change together, not separated convergence. Artifacts metadata only: 17222518537 sha256 a5822d4aea075e81be7c28f79b79632097b74390b532876625adb59db1072c54; 17224236944 sha256 5d89ea7775d6fd48e4fe59847dd02744012f3a12bd098e3c4347cb5284f07bec. No binary verification in this cycle.

RECHARGE-CLOSURE10 run49502512752 jobs152396287753 (72),152396288236 (60) reread: second record net B' -.06923524255/-.06923836199, energy loss .01110123125/.01110157636, positive viscous X recovery .001517850775/.001476016678, projection contribution -.00002883336/-.00010152643. Max B' algebra residual 1.11e-16; max pressure projection defect .00547272565/.01653959945. Retain all signed terms. No continuous RAW08 record checks performed this cycle; violation count unknown. Source PDFs 2.6 both located in library, title/opening snippets reviewed, not complete reread; EXIT63_PENDING still reports binary upload pending. No new native CORE/NEMESIS/NHC dispatch, no new DNS. Latest orchestrator 50252663515 three success, global_clock42 skipped. Protection read 403; main not edited. Next: independent NHC audit of localization and fixed-energy scaling, then focus on integral recovery conditioned on same trajectory and record history rather than universal instantaneous sign; existing DYADIC-RENEWAL71 remains a conditional target. Do not duplicate CAPTURE17/18.
