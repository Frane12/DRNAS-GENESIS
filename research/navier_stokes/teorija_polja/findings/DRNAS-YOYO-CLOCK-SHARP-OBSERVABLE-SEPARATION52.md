# P0 YOYO-CLOCK — sharp energy-clock range and unbounded observable separation (52)
17 December 2026. Start/prewrite HEAD c54a54edd8f4d09116fa40b9c52ac1e2b3f69139. Read canonical P0, #300/7791056260, 7796888603, 7814167425, 7814341503; #416/7814174527, 7814348679; preserve concurrent rev3.45–3.47 (seven commits since 51). This is a mathematical extension of the existing matched-damping shear control, not a repeat DNS, native execution or literature novelty claim. Target: sharp range of normalized energy time and lack of comparable enstrophy time at fixed initial Re, energy, and enstrophy.

## 1. Exact full unforced NS control on T3
Let the torus side be 2pi L, density one; fix nu>0, A>0. For integer n>=2 set q_n=3/(n²-1) and s=nu t/L². The solution
  u_n(t,x)=A [sqrt(1-q_n) exp(-s) cos(y/L)+sqrt(q_n) exp(-n²s) cos(n y/L)] e_x
is smooth, mean zero, divergence free, with constant pressure and zero nonlinear advection. No linearization: it solves full NS exactly. Use physical integrated E=||u||²/2, Y=||curl u||², V=(2pi L)^3. Orthogonality gives E0=VA²/4, Y0=2VA²/L², hence mu0=Y0/(2E0)=4/L², ell0=L/2, U0=A/sqrt(2), Re0=A L/(2 sqrt(2) nu). These are independent of n. Correction to arithmetic: Y0=2VA²/L² follows from (1-q)+n²q=4 and average cos²=1/2. The same full-y-period material slab of fixed mass has zero mean velocity, fixed volume, K=m E/V, J_rel=0 (periodic y, side traction work cancels), D=m nu Y/V. Pressure work zero; no positive net replenishment, no cycle or frequency. Fixed material labels advect in x only. 
  e_n(s)=E/E0=(1-q_n)e^(-2s)+q_n e^(-2n²s)
  y_n(s)=Y/Y0=[(1-q_n)e^(-2s)+n² q_n e^(-2n²s)]/4.
Both strictly decrease from 1 to 0; t_epsilon is the unique first (also persistent) fractional threshold. theta0=nu t/ell0²=4s. The actual dissipation time Theta=nu int Y/(2E) dt=-log(e_n)/2 is an identity, not independent prediction. For every n, K'=-D, so differences in normalization do not require a change of signed pressure or nonlinear work.

## 2. Sharp initial-clock range, not a single F(Re)
For ANY mean-zero smooth periodic shear with the same mu0=4/L², E/E0 is a weighted mixture of exp(-2 k²s) with integer |k|>=1 and weights w_k>=0, sum w_k=1, sum k² w_k=4. Jensen and the lowest nonzero eigenvalue imply
  exp(-8s) <= E/E0 <= exp(-2s).
Thus for fixed 0<eps<1, with theta_E=nu t_E/ell0²,
  (1/2) log(1/eps) <= theta_E <= 2 log(1/eps).
The lower endpoint is attained by n=2; the upper is a sharp supremum approached by n->infinity (q_n->0, e_n(s)->exp(-2s) uniformly, error <=q_n). For the fixed mean 4 the upper endpoint is not attained at positive times: some energy must lie above the first eigenvalue. This is a sharp range over the specified shear class, not a general NS lower bound. On mean-zero T3 the upper bound also holds for general unforced NS on regular intervals by E'=-nu Y and Poincare; it is an energy-threshold estimate, not enstrophy or continuation. The lower Jensen bound need not hold for evolving nonlinear spectra. No spectral gap assumed on R3.
Old #300/7796888603 already supplies n=2 and n=3 at matched damping; the new part is the sharp extremal theorem and n->infinity observable separation below, not another two-field counterexample.

## 3. Exact singular separation between energy and enstrophy clocks ACROSS DATA
For fixed eps in (1/4,1), take s=c/n². Then y_n(c/n²)->1/4+3 exp(-2c)/4. Strict monotonicity and comparison at c±delta around the unique limiting root give
  n² theta_Y -> 2 log[3/(4eps-1)].
Meanwhile theta_E -> 2 log(1/eps)>0. Consequently theta_E/theta_Y -> infinity, with fixed initial E,Y,Re,nu,volume and domain. At eps=1/2, the asymptotic ratio is n² log(2)/log(3). For eps<1/4, the fixed-s limiting enstrophy profile at positive s is exp(-2s)/4, and theta_Y ->2 log(1/(4eps)); the borderline eps=1/4 is excluded from the preceding asymptotics. More generally the same construction at fixed initial dimensionless mean M>1 (q=(M-1)/(n²-1)) gives fast enstrophy separation for eps>1/M. Choose M>1/eps to cover any fixed threshold, but do not change M within the compared data. 
Interpretation: energy is carried mainly by the fundamental mode while a vanishing fraction q_n of initial energy carries a finite fraction of the initial enstrophy at the high mode. The increasingly rapid enstrophy decay is purely viscous. This refutes a uniform positive lower bound for theta_Y at eps>1/4 from the fixed initial scalar data alone, and any uniform comparison theta_E<=C theta_Y from those scalars. It does NOT refute exact matched-Re scaling of the SAME dimensionless initial field. It also does not imply rapid decay of every diagnostic, finite exact rest, material dephasing or recurrent exchange. Across different initial data, higher Sobolev norms grow; each individual solution is smooth. Not a fixed-data blowup construction.
For comparison with P0 spectral renewal: at a cut k between 1/L and n/L, high-pass F_k=E0 q_n exp(-2n²s); nonlinear signed input identically zero, F'_k=-2nu(n/L)^2 F_k. Even for a cut proportional to n/L, k F_k/nu² is O(1/n) uniformly in time with all other parameters fixed. Large relative high-frequency enstrophy and fast enstrophy clock are not a high-output energy-concentration record. No use of ordinary energy loss as an extra sink or transfer cost; no proof of B_hi or R3 regularity.

## 4. Executed threshold checks, no PDE discretization
Preselected thresholds E/E0 and Y/Y0 = .9,.5,.2,.01; scipy brentq on exact scalar sums, xtol=1e-15, n=2,3,8,32,128. Exact Fraction check of initial weighted second moment for all 5; Jensen bounds and theta_Y<=theta_E for all 20 threshold pairs passed (the latter also follows by decreasing tilted spectral mean). These are deterministic evaluations of analytic solutions, not independent simulations; n=2,3 serve as existing control checks. Rounded dimensionless theta0:
|n|E90|E50|E20|E01|Y90|Y50|Y20|Y01|
|-|-|-|-|-|-|-|-|-|
|2|.052680258|.346573590|.804718956|2.30258509|.052680258|.346573590|.804718956|2.30258509|
|3|.055511121|.566866987|2.27900043|8.27033311|.027399313|.190547700|.524149457|5.49774439|
|8|.115748343|1.28871403|3.12129550|9.11276004|.004372333|.032909782|.348814988|6.34017132|
|32|.204847312|1.38042064|3.21300211|9.20446665|.000279096|.002139841|.440413383|6.43187793|
|128|.210354764|1.38592809|3.21850956|9.20997411|.000017467|.000134085|.445920836|6.43738538|
At n=128 theta_E50/theta_Y50=10336.20; n²theta_Y50=2.1968464 versus limit 2 log 3=2.1972246. Reproduction:
```python
import math
from fractions import Fraction
from scipy.optimize import brentq
for n in [2,3,8,32,128]:
    q=Fraction(3,n*n-1)
    assert 1-q+n*n*q==4
    q=float(q)
    def e(s): return (1-q)*math.exp(-2*s)+q*math.exp(-2*n*n*s)
    def y(s): return ((1-q)*math.exp(-2*s)+n*n*q*math.exp(-2*n*n*s))/4
    for eps in [.9,.5,.2,.01]:
        se=brentq(lambda s:e(s)-eps,0,4,xtol=1e-15)
        sy=brentq(lambda s:y(s)-eps,0,4,xtol=1e-15)
        assert math.log(1/eps)/8-1e-13<=se<=math.log(1/eps)/2+1e-13
        assert sy<=se+1e-13
        print(n,eps,4*se,4*sy)
```
No spatial/time-step approximation in this analytical solution, no DNS mesh/dt certificate. Root evaluations are floating point, proofs independent of those values. For matched-Re validation choose A' = a A, nu'=a nu at fixed L,n; t'=t/a and theta0 invariant identically for both observables. This is a known scaling check, not an empirical coupled-field holdout. The missing empirical test remains a complete same-dimensionless-shape, matched-Re, nontrivially coupled trajectory pair at different viscosities, refined separately in N/dt, with signed flux and material/window definitions and predeclared persistent thresholds. Different n intentionally changes dimensionless initial shape, so this is a negative control, not the matched-shape test.

## 5. Operations
Five priority runs49648202110/49648784770/49649696068/49654108754/49660793690 verified 14/10/17/12/1 successful jobs and 54 unchanged artifact IDs. RECORD49 run49777187164 four jobs success, recovery49753901034 success, previous NEMESIS50065099119 success/skipped, same artifact IDs. Start HEAD push-run query empty, no new logs or bytes among these scoped runs; no repository-wide run list supplied by connector. New orchestrator rev3.47 already audits PR433 and 1085 old sampled windows, no new complete crossing; keep its distinct all-chain low-triad result intact. RHYTHM30/30B explicitly reported no new full-state decaying matched history and no completed material normalization. Existing torus/marker archives and previous audits preserved, not re-downloaded. Historical YOYO01–16/TURNOVER/256³ and CLOCK inventory incomplete, no claim of exhaustive coverage. No registered native dispatch invoked (CORE/NEMESIS/NHC NOT_RUN); no duplicate jobs, no new DNS, no change to other ledgers or proof memory. Next single priority: identify actual compatible same-field late coupled decay/record history for threshold and signed-input analysis before considering any missing native input. General R3 OPEN.
