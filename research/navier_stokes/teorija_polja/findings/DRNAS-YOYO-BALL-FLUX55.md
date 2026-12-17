# P0 YO-YO — signed real-space ball flux and critical renewal (55)
17 December 2026. Start and prewrite HEAD baf3ddaed6763e55a8d09c902d4aaaf297058906. Research only; independent NHC review pending. Read canonical P0, #300 original CLOCK directive 7791056260, RHYTHM43/44, #416 stride-two 7819786969, TANGENT-CLOCK54 (84bd525) and latest RECHARGE-ANGLE08 dual stress floor. Distinct from the prior stress-action and angle routes: direct signed longitudinal increment transfer, no assumption of isotropy, periodicity in time, positive pressure work or a phase law. The Karman–Howarth–Monin identity is classical, see https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/on-the-simultaneous-cascades-of-energy-helicity-and-enstrophy-in-incompressible-homogeneous-turbulence/FEE2CD4359617A15933561AF1B2A1DDB ; no literature novelty claim. Scoped code searches for Karman/Kármán, structure function, increment flux, Duchon Robert returned no results (not exhaustive). No new DNS or duplicate dispatch.

## 1. Exact signed physical-separation budget
Smooth unforced solenoidal finite-energy R3 on a regular prefix [s,T), nu>0, physical L2 and unitary Fourier. Start in H1, sufficient smoothness on compact regular intervals for integrations (or approximation). For a displacement h define
  delta_h u(x)=u(x+h)-u(x);
  S2(h)=int_R3 |delta_h u|^2 dx;
  S3(h)=int_R3 delta_h u |delta_h u|^2 dx.
Let L(r)=(4pi)^(-1) int_S2 n.S3(r n) dOmega, r>0.
Global spatial integration of the difference equation, using div u=0, yields
  partial_t S2 + div_h S3=2nu Delta_h S2-4nu Y,   Y=||grad u||_2^2.
For example R(h)=int u(x).u(x+h)dx satisfies R_t=(1/2)div_h S3+2nu Delta_h R. Pressure terms vanish by spatial integration by parts against each translated solenoidal velocity; they do not vanish from a material packet's local energy equation. S2=2||u||^2-2R and ||u||^2'=-2nu Y yield the stated sign/factors. No ensemble or isotropy assumption, just spatial translation and sphere integration.

Let B_r=(1/(4 |ball_r|)) int_ball_r S2(h)dh. Fourier:
  B_r=(1/2)int m(r|xi|)|uhat|^2 dxi,
  m(z)=1-3(sin z-z cos z)/z^3, m(0)=0.
The exact signed budget is
  B_r'=J_r-D_r,
  J_r=-3 L(r)/(4r),
  D_r=nu int |xi|^2 m(r|xi|)|uhat|^2 dxi>=0.
The factor 3/r is sphere area divided by ball volume; D_r is the existing physical dissipation with a nonnegative spectral weight, not a second sink. m can exceed 1 and is not monotone in z, so B_r is not a nested sharp high-pass stock; do not identify J_r with RAW08 P_rho, B_hi or local signed pressure. A negative longitudinal third-order moment is positive transfer into this diagnostic. Use a fixed r within each interval; changing r adds a scale derivative.

## 2. Exact bridge to actual critical high-frequency energy
Write m(z)=E[1-cos(z a)] where a is the first coordinate of the uniform unit-ball distribution, density (3/4)(1-a^2), -1<a<1. Hence 0<=m<=min(z^2/10,2). For 0<=z<=2, 1-cos(za)>=(za)^2/3 (Taylor remainder), so m>=z^2/15. For z>=2, |1-m|<=3 sqrt(1+z^2)/z^3<=3 sqrt(5)/8, hence m>=1/15. In particular
  (1/15)min(z^2,1)<=m(z)<=min(z^2/10,2).
Define F_K=(1/2)int_{|xi|>=K}|uhat|^2 and K=1/r (distinct from the material K in P0). Define the dimensionless actual signed dose
  q_r(s,t)= -3/(4 nu^2 r^2) int_s^t L(r,v)dv.
Integrating the exact budget, without dropping negative work inside the integral, gives
  F_(1/r)(t)/(nu^2 r) <=15 B_r(t)/(nu^2 r)
     <= 15 [ r Y(s)/(20 nu^2) + q_r(s,t) ].
This maps measured longitudinal net work to a sharp high-tail record observable. The bracket is necessarily nonnegative; negative q may occur. The exact weighted viscous term can be retained as subtraction. If a target is a positive sharp-tail level F_K(t)/(nu^2 r)>=H, then necessarily q_r(s,t)>=H/15-rY(s)/(20nu^2). This is a conservative necessary supply, not the existing corrected eightfold first-record criterion. It applies without threshold angle transitions and without assuming a monotone stock or that all breakdowns involve a specified event. L has dimensions L^6/T^3, J and D L^5/T^3, B L^5/T^2, q dimensionless. Scaling u_lambda=lambda u(lambda x,lambda^2t) at fixed nu maps r->r/lambda and preserves q on matching intervals. T3 normalized spatial means have different dimensional constants in physical-energy norms; use separate convention.

## 3. Exact joint-radius critical identity and a conditional continuation criterion
A useful cancellation-free positive kernel integral (not a sign assumption about J):
  int_0^infty m(z) dz/z^2 = (pi/2) E|a| = 3pi/16,
by Tonelli and the classical cosine integral. E|a|=3/8. Consequently, on a smooth prefix,
  int_0^infty B_r dr/r^2 = (3pi/32)||Lambda^(1/2)u||_2^2,
  int_0^infty D_r dr/r^2 = (3pi nu/16)||Lambda^(3/2)u||_2^2,
where Lambda=(-Delta)^(1/2).
For a FIXED finite R>0 the truncated stock M_R=int_0^R B_r dr/r^2 and its dissipation control respectively the high |xi|>=1/R portions of these two critical norms: the spectral weights use int_0^(R|xi|) m(z)dz/z^2 >=1/15 for those frequencies. Their exact integrated signed source is
  M_R(t)+int_s^t int_0^R D_r dr/r^2 dv
    = M_R(s) - (3/4)int_s^t int_0^R L(r,v) dr/r^3 dv.
No additional physical dissipative budget and no counting nested tails as independent loss. For justification on each compact regular interval use the smooth difference bound below; D and B nonnegative allow Tonelli. The signed integral is defined on the regular prefix, not assumed convergent at a possible endpoint.

Conditional theorem: if T<infty and
  sup_(s<=t<T) [ -int_s^t int_0^R L(r,v) dr/r^3 dv ] <infty
for any fixed R>0, then the H1 solution continues through T. Indeed the positive stocks bound high Hdot^(1/2) uniformly and time-integrated high Hdot^(3/2). The low modes are controlled by energy (uniform) and int Y (time); interpolation gives int_s^T Y^2 finite. The ordinary H1 estimate Y'<=C nu^-3 Y^3, then Gronwall with coefficient C nu^-3 Y^2, gives bounded Y and continuation. No assumed global cap. Conversely H1 continuation implies bounded Y and int X finite, X=||Delta u||_2^2. The fundamental theorem of calculus in h and Sobolev interpolation give
  |L(r,v)| <= ||delta_(rn) u||_3^3 averaged over n
             <= C r^3 ||grad u||_3^3
             <= C r^3 Y^(3/4) X^(3/4).
Therefore int_s^T int_0^R |L| dr/r^3 dv <= C R sup Y^(3/4) (T-s)^(1/4)(int X)^(3/4).
In particular define A(r)=sup_(s<=t<T) q_r(s,t)>=0. The independent sufficient condition int_0^R A(r)dr/r<infty also gives the preceding signed-prefix bound, and regular continuation implies A(r)=O(r) and hence this integrability. This is a characterization/alternative continuation criterion, NOT a proof of the required bound from E0. Merely knowing ordinary physical energy loss gives no uniform control of the signed double integral at a possible endpoint. It also does not say that pointwise flux is always positive or always negative. On R3 global pressure cancels from this translation-invariant scalar, but pressure-mediated local redistribution remains in u's evolution and in the distinct material receiver of RHYTHM44. Do not add these two diagnostics as energy sources.

## 4. Executed independent finite tests of the NEW observable (no time evolution)
Exact smooth periodic invariant 2D3C family initial field u=(sin y,0,cos x+alpha cos(x+y)), alpha=+/-3, pressure constant, normalized T3 spatial means. These are matched initial Fourier powers and E,Y and initial viscous length, differing in phase. Full unforced NS preserves class u=(e^(-nu t)sin y,0,w(x,y,t)); w_t+e^(-nu t)sin y w_x=nu Delta w. Initial nonlinear work in the two w modes is +alpha/4 at |k|=1 and -alpha/4 at |k|=sqrt(2). Thus J_r(0)=alpha[m(r)-m(sqrt(2)r)]/4 exactly. Independently the spatial mean of the third-order longitudinal increment is alpha*n_x/2 times Im[(exp(i h_y)-1)(exp(i h_x)-1) conj(exp(i(h_x+h_y))-1)], h=rn; follows by integrating x,y trigonometric products. Direct spherical quadrature (Gauss-Legendre 32/64 polar nodes, 64/128 uniform azimuths) on 9 radii .025,.05,.25,.5,1,2,4,8,12, both phases, 18 related static panels. Max absolute spectral-versus-direct flux discrepancy 6.795e-16; max angular-refinement difference 4.719e-16. At alpha=-3, r=1 J=+.0673031857593, r=2 +.1916179207694, r=12 -.0158150668686; phase reversal flips all signs. This is a direct adverse control of universal positive or negative flux and of a radius-monotonicity assumption: ball weight oscillates. No inference about continuous time or general R3 sign. Separately 10,000 sampled kernel checks minimum m/min(z²,1)=.0965018793 (>1/15; analytic proof above). Kernel integral quadrature on [0,100] plus 1/100 tail .589048606606 vs exact .589048622548; tail correction error bounded by 3/(4*100^4)+1/100^3. No new evolved field, spatial DNS/dt convergence, archive reanalysis or interval certificate. The initial analytic fields suffice for sign controls; no new CLOCK time thresholds claimed. This is not a blind holdout. Local check.py SHA256 42b2ccce2219f2020e669546aaf5cfaff15f6329b9a3f8c1a332035fd0c4c8c9, results.json c03ec45fa302bc9d5fa6686e27e0f3522c61c480a1c26e6b20c77aab6fb751d4; binary upload not claimed.
Reproduce the core quadrature with Python NumPy/SciPy:
```python
import numpy as np
from scipy.special import spherical_jn
from numpy.polynomial.legendre import leggauss
for alpha in (-3,3):
    for r in (.025,.05,.25,.5,1,2,4,8,12):
        mu,w=leggauss(64); az=np.arange(128)*np.pi/64
        nx=np.sqrt(1-mu[:,None]**2)*np.cos(az)[None,:]
        ny=np.sqrt(1-mu[:,None]**2)*np.sin(az)[None,:]
        a=np.expm1(1j*r*nx); b=np.expm1(1j*r*(nx+ny))
        c=np.expm1(1j*r*ny)
        L=np.sum(w*np.mean(alpha*nx*np.imag(c*a*np.conj(b))/2,axis=1))/2
        m=lambda z:1-3*spherical_jn(1,z)/z
        assert abs(-3*L/(4*r)-alpha*(m(r)-m(np.sqrt(2)*r))/4)<2e-13
```

## 5. Operations and next single priority
Five original campaign runs49648202110/49648784770/49649696068/49654108754/49660793690 verified latest first-page job statuses 14/10/17/12/1 successes and 54 artifact IDs unchanged. RECORD49 run49777187164 four jobs success, recovery49753901034 success, RHYTHM16 run50065099119 prior success/skipped, RECHARGE49495633293 3/3; scoped artifact IDs/digests match prior ledgers. Latest NS-SAT50103014750 proof_chain/orchestrate/autonomous_research success, global_clock42_audit skipped; artifacts17140405436/17139504543/17139304666/17138729246. Already noted by adjacent audit; no duplicate log download or repeat old tests. HEAD push/schedule run queries empty (not exhaustive Actions enumeration). Previous RHYTHM44 near/far signed receiver and stride-two recurrence remain intact; no main index/STATUS/proof-memory or schedule edits. No new verified registered dispatch route or uncovered matched-Re full-state input established, native CORE/NEMESIS/NHC NOT_RUN. Historical YOYO-CLOCK inventory and 18 RAW08 windows remain incomplete.
Next: compute actual signed q_r on a verified late same-field full-state archive (including sampled time error and radius truncation); compare against sharp tail and same-window signed ledger, not against pressure source magnitude alone. If full histories missing, state the gap rather than repeating coarse evolutions. The mathematical missing step is a fixed-data bound on cumulative small-separation signed transfer, not another equivalent identity. Global R3 OPEN.
