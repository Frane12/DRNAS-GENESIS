# P0 YOYO-CLOCK — matched initial dissipation curvature, separated clocks (53)
17 December 2026. Start and prewrite HEAD b03df57a82b3217ffc9bef1ee3885c5c33148dcd. Read canonical P0, CLOCK52 (14c9284195b88093bf29a4d2623e48284b6e857e), #300 directive 7791056260 and RHYTHM33 7816170417, #416 7816028369 and 7816177553, rev3.48 documents and global map. No claim of literature novelty. This strengthens the CLOCK negative control: match the second radial spectral moment as well as E,Y, so initial energy curvature, initial length slope, and initial dissipation-clock curvature agree. New three-mode family B, not another DNS of family A. Not the parallel material occupation or mixed-helicity work.

## 1. Exact full periodic NS
Use the CLOCK52 torus of side 2pi L, density one, volume V, viscosity nu>0, common velocity amplitude U>0. For any positive finite weights p_k with sum 1, the field
  u=U sum_k sqrt(p_k) exp(-k² nu t/L²) cos(k y/L) e_x
is a genuine full unforced NS solution, with zero advective term, constant pressure, and exact heat evolution. E0=VU²/4, e(s)=E/E0=sum p_k exp(-2k²s), s=nu t/L². Y=||curl u||², X=||grad curl u||². For M_j=sum p_k k^(2j), initially Y0=2E0 M1/L², X0=2E0 M2/L⁴. All integrations physical, not mean-normalized unless divided by V.

For integers n>=3 put m=n². Family A is CLOCK52's weights p_1=1-3/(n²-1), p_n=3/(n²-1). New family B has support {1,2,m} and weights
  b_1=(n²-4)/(m²-1),
  b_m=3(n²-4)/[(m²-4)(m²-1)],
  b_2=1-b_1-b_m.
They are strictly positive: b_1<1/n², b_m<3/[n²(n⁴-4)] for n>=3. Direct algebra gives in BOTH families
  M0=1, M1=4, M2=3n²+4.
For B this follows from -3 b_1+(m²-4)b_m=0 and -15 b_1+(m⁴-16)b_m=3(n²-4). The match is between A_n and B_n at each n; X0 grows across pairs, not fixed across the whole sequence.

Thus both have exactly identical E0,Y0,X0, U_rms=U/sqrt(2), ell0=sqrt(2E0/Y0)=L/2, Re0=U L/(2 sqrt(2) nu), initial spectral variance, initial dissipation rate E'=-nu Y, energy curvature E''=2nu² X, enstrophy slope Y'=-2nu X, and initial ell' (use ell²=2E/Y). Both have zero initial and later nonlinear input and pressure work; no need to assume this in general NS. For the dissipation clock Theta=nu int_0^t Y/(2E) dr=-(1/2)log e, even its first TWO time derivatives initially coincide because E,E',E'' coincide. In dimensionless theta=nu t/ell0²=4s, dTheta/dtheta at zero is 1, second derivative -(M2-16)/8. These are inverse-time and inverse-time-squared derivatives in physical t after multiplying by 4nu/L² and its square, respectively. All moments above are dimensionless powers of integer frequencies; the L factors in X,Y restore physical dimensions.

## 2. Analytic separation of actual clocks despite these matches
Let theta_E and theta_Y denote the first (persistent here) thresholds E/E0=eps and Y/Y0=eps for any fixed eps in (0,1). Each is unique by strict decay. In dimensionless theta the modal exponential is exp(-k² theta/2). Family A, for eps in (1/4,1), satisfies the CLOCK52 asymptotic
  n² theta_Y^A -> 2 log[3/(4eps-1)], theta_E^A -> 2 log(1/eps).
For clarity: substitute theta=c/n² into Y/Y0, whose limit is 1/4+3 exp(-c/2)/4; strict monotonicity brackets the limiting root. For energy, the high-mode weight goes to zero, uniformly in theta>=0.

In family B, b_1->0, m² b_m->0 and b_2->1. In fact b_1=O(n^-2), b_m=O(n^-6), m² b_m=O(n^-2). Therefore E/E0 and Y/Y0 both converge uniformly for theta>=0 to exp(-2theta). Monotone root bracketing gives
  theta_E^B -> (1/2)log(1/eps), theta_Y^B -> (1/2)log(1/eps).
Consequently, for eps in (1/4,1),
  theta_Y^B/theta_Y^A ~ n² log(1/eps)/[4 log(3/(4eps-1))] -> infinity.
For eps=.5 coefficient is log(2)/(4 log(3)). The ratios are across fields with matching initial E,Y,X, not across different observables in one field as in CLOCK52. In particular NO positive clock prediction based only on these shared initial scalars (even allowing X0 to vary with n), nu, volume, initial Re, and initial first and second energy derivatives can be within a universal finite multiplicative factor of true theta_Y for every smooth datum in this class. If both predictions were within factor C, their actual times could differ by at most C², contradicting the limit. This is stronger than merely failure of a predictor based on Re alone; it does not rule out field-dependent prediction, finite bounds with X-dependent uncertainty, or matched-Re scaling of the SAME dimensionless initial shape.

The separation persists using the ACTUAL accumulated dissipation clock, evaluated at the enstrophy threshold. For A the energy profile there tends to 1, so Theta_Y^A ->0. For B it tends to eps by uniform convergence and root limit, so Theta_Y^B -> (1/2)log(1/eps). This distinguishes threshold-time prediction from the identity Theta_E=(1/2)log(1/eps) at a prescribed energy threshold. No new sink, monotone law for general Q, or frequency claimed. For eps<=1/4 the fast A asymptotics above are NOT asserted.

## 3. Connection and limitation for signed renewal P0
For the same full-y-period material slab convention of CLOCK52, K=m_packet E/V and K'=-D, no net signed traction supply. Both fields' Fourier modes have zero signed nonlinear transfer for every cut. A high-pass cut between 2/L and n/L contains only the high mode of each field, so the supremum of k F_k/nu² over such cuts is at most E0 n p_n/(L nu²)=O(1/n) for A; even allowing k near m/L in B gives E0 m b_m/(L nu²)=O(n^-4). Each tail stock decreases, with no B_hi production, despite arbitrarily disparate enstrophy clocks. This is a negative control separating initial damping data and actual normalization time from positive nonlinear renewal, not a proof of the current mixed/interface record gate. No extrapolation to R3: periodic shear extended over all R3 would not have finite physical energy. Every individual periodic solution here is smooth; no singularity or true recurrent event. The missing empirical test remains nontrivially coupled same-shape matched-Re pairs with late record histories, separate spatial and dt refinements, signed pressure/flux and fixed persistent thresholds.

## 4. Executed independent arithmetic and root evaluation
Python standard library Fraction exact moment checks, n=3..1000 (998 matched pairs); all positivity and moment identities passed. Four predeclared thresholds .9,.5,.2,.01; n=3,8,32,128,512; both fields, both observables, 80 bisection roots with absolute threshold residual <1e-12. These are analytic solution evaluations, NOT evolved DNS, N/dt convergence, or interval-certified numerical roots. Values for eps=.5:
|n|theta_E^A|theta_Y^A|theta_E^B|theta_Y^B|theta_Y^B/theta_Y^A|
|-|-|-|-|-|-|
|3|.566866986516|.190547699746|.367909520204|.326455194097|1.71324658|
|8|1.28871403278|.0329097820531|.351631199039|.342284319133|10.4006863|
|32|1.38042064177|.00213984089538|.346905492596|.346291543721|161.83051|
|128|1.38592809429|.000134084864797|.346594393034|.346555907428|2584.60124|
|512|1.38627147272|.00000838165640707|.346574890681|.346572484887|41348.9253|
At n512 the actual accumulated Theta at Y50 was .00000591010993254 (A) and .346571184497 (B). Exact proof does not depend on these evaluations.
Reproduction:
```python
from fractions import Fraction as F
import math
def weights(n):
    m=n*n
    a={1:1-F(3,n*n-1),n:F(3,n*n-1)}
    b={1:F(n*n-4,m*m-1),m:F(3*(n*n-4),(m*m-4)*(m*m-1))}
    b[2]=1-b[1]-b[m]
    return a,b
def root(p,j,e):
    norm=sum(float(w)*k**(2*j) for k,w in p.items())
    def val(t):
        return sum(float(w)*k**(2*j)*math.exp(-k*k*t/2) for k,w in p.items())/norm
    lo=0; hi=2*math.log(1/e)
    for _ in range(100):
        mid=(lo+hi)/2
        if val(mid)>e: lo=mid
        else: hi=mid
    t=(lo+hi)/2
    assert abs(val(t)-e)<1e-12
    return t
for n in range(3,1001):
    for p in weights(n):
        assert all(w>0 for w in p.values())
        assert [sum(w*k**(2*j) for k,w in p.items()) for j in range(3)]==[1,4,3*n*n+4]
for n in (3,8,32,128,512):
    a,b=weights(n)
    for eps in (.9,.5,.2,.01):
        v=[root(p,j,eps) for p in (a,b) for j in (0,1)]
        print(n,eps,v,v[3]/v[1])
```

## 5. Scoped operations and next
Verified priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes and 54 unchanged artifact IDs, none listed expired. Orchestrator runs 50104077928 (job154483117279, artifacts17139991703/17138219861) and 50103014750 (3 successful +1 skipped, artifacts17140405436/17139504543/17139304666/17138729246) match rev3.48 existing IDs, not new results. Previous 50065099119 success/skipped artifact17122465707, 49502512752 2/2 artifacts16861630328/16861370897, 49495633293 3/3 artifacts16858375545/16857438615/16856674019. HEAD push runs empty. No new scoped log or artifact ID, so no old log/byte replay; current connector has job-log retrieval but no exhaustive repository-wide Actions listing or registered native dispatch action. No claim of exhaustive coverage. Read concurrent RHYTHM33 and rev3.48; no mutation of their findings, main documents/index or proof memory. Historical CLOCK inventory remains incomplete; no new coupled matched-shape holdout verified. CORE/NEMESIS/NHC NOT_RUN, no new DNS. Next single priority: identify actual compatible same-field late coupled decay/record archive with nonzero signed renewal and predeclared thresholds; do not generate more scalar heat controls without a separate missing hypothesis. Global R3 OPEN.
