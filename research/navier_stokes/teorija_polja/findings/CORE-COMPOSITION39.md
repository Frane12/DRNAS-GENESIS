# DRNAS CORE COMPOSITION39 — unified signed dynamics
14 December 2026. RESEARCH_ONLY. Base main cca50f61ebe1dc34282856e3132f09230a0ea665.
Domain: smooth unforced incompressible NS, normalized periodic T^3, constant nu>0. Continuous identities are distinct from the numerical Galerkin replay. R^3 global regularity OPEN.

## Composition on a single state
A=-Delta, omega=curl u, S=sym grad u, N=Leray(u cross omega), m=||u||²=2E, Z=||omega||²/2, J=||Au||², P=<Au,N>, rho=2Z/m, W=J/m-rho².
E'=-2nu Z; Z'=P-nu J; rho'=2(P/m-nu W).
H=<u,omega>, H'=-2nu<omega,Au>.
With eta=H/m, U=rho-eta², c=<omega,Au>/m-eta rho, y=(A-rho)u-(c/U)(omega-eta u) (U>0), P=<y,N>, P²<=m(W-c²/U)||N||². U=0 separately.
For v=Q_K u (fixed high sector), M=||v||², B=||curl v||², h=<v,curl v>, Y=MB-h², G=MAv-2h curl v+Bv:
Y'=2[M<Av,N(v)>+<G,N(u)-N(v)>-nu D_G], D_G=B²+M||Av||²-2h<curl v,Av>.
All nonlinear sources signed, not assumed dissipative.
Full P'=||S omega||²-<omega,Hess(p) omega>+nu[2<Delta omega,S omega>+<omega,(Delta S)omega>].
For an actual fixed Galerkin trajectory with RHS Pi_K N-nu Au, subtract DP(u)[(I-Pi_K)N] from the full P' expression. This correction is essential; the full PDE residual must not be hidden.
H_s=exp(-nu s A); Phi_P=int_0^ell P(H_s u) ds, C_P=int_0^ell DP(H_s u)[H_s N(u)] ds.
Q=Z-lambda E+Phi_P; Q'=P(H_ell u)+C_P-nu(J-2lambda Z).
Along the truncated path C_P uses Pi_K N instead of N. The difference is another signed tail correction. Numerical local test uses lambda=0, ell=.08, five-point Gauss-Legendre; derivative identity checked at selected times, not integrated in time.
These identities form a vector ledger, not a closed low-dimensional model or a Lyapunov theorem.

## New local experiment, executed outside GitHub
NumPy Fourier-Galerkin RK4, strict 4 max|k_i|<n for quartic checks; pressure evaluated from full quadratic field. Turn input from LOCAL38; random ten conjugate-mode pairs seeded 739 and their negatives. Five configurations, two independent initial structures, not a blind holdout. No independent continuum error enclosure. Numerical peak by linear zero interpolation.
|case|n|steps|nu|T|E0 -> E1|Z0 -> Z1|rho0 -> rho1|peak t|max omitted RHS L2|
|---|---:|---:|---:|---:|---|---|---|---|---|
|Turn|24|30|.001|.03|3.03515625 -> 3.03424590149|15.171875 -> 15.17215736428|4.998712999 -> 5.000305795|.016715894774|.0017841837801|
|Turn|32|60|.001|.03|3.03515625 -> 3.03424590149|15.171875 -> 15.17215736633|4.998712999 -> 5.000305796|.016716234619|.00005981762975|
|plus|24|20|.002|.04|.5 -> .499488878527|3.19657597422 -> 3.19434820646|6.39315194844 -> 6.39523389566|-|.0279435358466|
|minus|24|20|.002|.04|.5 -> .499488186044|3.19657597422 -> 3.20299386773|6.39315194844 -> 6.41255180247|-|.0275405898888|
|plus|32|40|.002|.04|.5 -> .499488878447|3.19657597422 -> 3.19435071435|6.39315194844 -> 6.39523891760|-|.00244749918801|

Max defects across the five: basic ledger (including Gram) 2.8422e-14, pressure identity 7.3269e-14, heat clock derivative 2.4425e-15, RK4 integrated E/Z/rho 1.3809e-13. These small defects check identities on shared discrete states, not true solution error.
Turn initial P=.25, P'=-5.44499926 = 18.939453125 - 24.380952381 - .0035 (tail initially negligible). Random plus P(0)=-.10840742137 and minus P(0)=+.10840742137 at identical modal energies; pressure contribution at both starts +.6186793682. Pressure is not universally damping. Spatial and time resolution were changed jointly; a separate convergence study remains necessary.
Turn 32 gives peak within previously reported LOCAL38 conditional bracket (.0167039,.0167289); this is a numerical cross-check, not an independent proof.
## Existing completed CORE studies integrated in the research ledger
- [CORE 35–38](https://github.com/Frane12/DRNAS-GENESIS/blob/main/research/navier_stokes/teorija_polja/findings/CORE-STRAIN-LOCAL35-38.md): H05 strict local decrease 128/128 under comparison premises, H12 14/128; frozen holdout 2/12, targeted 6/12.
- [GRAM-NONLINEAR-TAIL37](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49235329950): six completed successful jobs. Broad 40³ dt=.0025: clock ledger 3.77e-11; int C=.00572651336 with high-high=.00572650358. Best cap=1820.40818, dramatically looser than actual source. Not an a priori closure.
- [CROSS-DUAL38](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49233989543): separate branch, eight successful jobs; native log proves four affine implications and refutes four missing-premise variants; 10,000 exact algebra fixtures. Seed382 48³, second Picard H1-like reported error (second component) 10.9731 vs first 9.0601: not universal improvement; no PDE certificate. Do not equate affine implication proof with global NS.
- [COMPOSITION39 replay](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49236728023): launched on this branch; it replays moving-clock36, nonlinear-tail37, exact relations37 and local38 in one workflow (not a single new native solver).
## Next step
Use common full-field state, include every signed tail and cross term in a joint error budget; tighten the high-high source cap before attempting H12 continuation. Separate spatial and temporal refinement; repeat fixed frozen holdout without tuning; independent audit of rational comparisons. No update to original holdout count or global regularity claim. This report is not a new main PDF or a merge of every historical DRNAS module.

## Final CI status and H12 follow-up
COMPOSITION39 replay 9/9 successful executions, not a unified new native solver. [H12 CLOSURE40 and PHASE40](CORE-H12-CLOSURE40.md) now records targeted full-residual comparison through 36/256 = 18/128 (t=25/32), with full-window Galerkin controls distinguished from continuum certificates. Frozen holdout and full-case count unchanged.
