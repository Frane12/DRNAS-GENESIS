# P0 YO-YO — reciprocal Gaussian obstruction (62), 18 Dec 2026

Initial/prewrite HEAD 314e4e7f2a4474d269be0cdaff3af8cc670859a7. Read canonical directive, RECORD60, RECIPROCAL61, CLOCK53, #300/7791056260, RHYTHM52 and #416/7828225843, /7828647114, /7828817226. Distinct from repeated pressure partitions and heat-shear CLOCK controls. No literature novelty claim.

## Exact finite-energy R3 negative control

At t=0 take smooth rapidly decaying solenoidal data u(x)=A exp(-|x|²/(2 ell²)) (-x2/ell,x1/ell,0), A,ell>0, fixed nu>0. Write a=A ell/nu. It generates a local smooth full NS solution, not a prescribed steady field. With E=||u||²/2, Y=||omega||², X=||grad omega||² and M=||omega||inf, direct Gaussian integration or Fourier transform gives
 E0=pi^(3/2) A² ell³/2, Y0=5 E0/ell², X0=(7/2)Y0/ell², M0=2A/ell.
For M, in dimensionless coordinates q=x1²+x2², s=|x|², |omega|²/(A/ell)²=e^(-s)[4+q(s-4)]<=4, attained at zero (for s>=4 use e^-s(s-2)²<=4).

Let O=diag(-1,1,1). Then u(Ox)=-O u(x), omega(Ox)=O omega(x), S(Ox)=-O S(x) O^T. Thus P=int omega.S omega=0 at t=0; Y'(0)=-2nu X0<0. For the directed Biot-Savart integrand of 61, the longitudinal projection is invariant under simultaneous reflection of x,y, whereas the scalar triple product reverses sign. Every reflection-invariant symmetric HH mask with a radial distance cutoff (including arbitrary amplitude threshold for H) therefore has P_A(0)=0. No claim that this parity persists under the nonlinear evolution. Explicit pressure gradient drops out of curl, not out of the signed material traction identity.

The positive diagnostic of 61 does NOT inherit that sign cancellation. Radial vorticity spectral density is proportional to k^6 exp(-ell² k²), because velocity Fourier transform has one factor of k and curl another, with radial measure k². For dimensionless r, spherical normalized correlation C(r)=exp(-r²/4)(1-r²/3+r^4/60) by applying the radial Laplacian twice to the Gaussian. Hence for R=b ell,
 I_R/Y0=8pi int_0^b (1-C(r)) dr/r,
 g_R=c M I_R/(2nu X) = a * [ (3/(4pi)) (I_R/Y0)/(7/2) ], c=3/(4pi).
At b=1, g_R/a=0.44834556156055055 (quadrature); g_R positive and arbitrarily large, despite P_A=0. For each fixed sufficiently large a, by continuity the global positive diagnostic remains >1 and full Y decreases on some short interval. This is a countercontrol to interpreting the gate as a necessary condition for actual instantaneous damping, NOT to the sufficient-gap implication of 61.

Even with actual remaining energy budget, not an arbitrary scalar choice: nondimensionalize x/ell, advective time tau=A t/ell, velocity u/A. Dimensionless viscosity=1/a. For a>=1, the standard smooth local H^s estimate (s sufficiently large, e.g. integer s>=5) gives a common short advective existence time and uniform H^s and time derivative H^(s-2) bounds for these fixed dimensionless initial data. Therefore dimensionless Y(tau)/E0dim=5+O(tau) uniformly as tau->0. Take the regular comparison horizon T=ell²/(nu a²), i.e. tau=1/a, for sufficiently large a. By the exact energy identity d(0)=(E0-E(T))/E0=(1/a) int_0^(1/a) Ydim/E0dim d tau =5/a²+O(a^-3). L0=E0/nu²=pi^(3/2) a² ell/2, hence R_bad(0)/ell=(pi^(3/2)/8)a² d(0) log²(e/d(0))->infinity. Since I_R increases with R, g_Rbad(0)>=g_ell(0)->infinity. Choose ell=Lref/a³ with fixed Lref>0: E0=pi^(3/2) nu² Lref/(2a)->0, R_bad(0)->0, d(0)->0, yet g_Rbad(0)->infinity. High-vorticity volume upper bound L0³ sqrt(d) also tends to zero. This demonstrates that small E0, small actual dissipation fraction, and small spatial support bound alone cannot provide a uniform strict spectral gap at the angular cutoff. This family changes the initial data and uses regular horizons, NOT a single singular trajectory, actual final record ascents or the additional rho_n restriction. It does NOT disprove a fixed-data late record gap for R_n=min(rho_n,R_bad). No unconditional R3 continuation result. Units: a,g,d dimensionless, E0 L^5/T², Y L³/T², X L/T², R_bad L. At this comparison horizon Theta(T)=-log(1-d)/2; not independent prediction. K'=J_rel-D and B_hi ledger are distinct, no double pressure/viscosity accounting.

## Executed independent checks (static, not DNS)
80 radial Fourier autocorrelation checks, max abs difference 3.331e-16; six increment quadratures using analytic correlation and independent radial Fourier integral, max difference 7.106e-15; 10,000 seeded reflected pairs, maximum abs odd-integrand residual 0 (floating-point). At b=.125,.25,.5,1,2,4, g_R/a= .007798785803,.031031467286,.121559823609,.448345561561,1.344825182594,2.600533752941. No grid/dt evolution or independent NHC. Reproduction (Python scipy/numpy):
```python
import numpy as np
from math import pi, exp, expm1
from scipy.integrate import quad
from scipy.special import gamma
def f(r):
    s=r*r
    return -expm1(-s/4)+exp(-s/4)*(s/3-s*s/60)
def radial(r):
    return quad(lambda k:k**6*exp(-k*k)*(1-np.sinc(k*r/pi)),0,15,epsabs=1e-12,epsrel=1e-12)[0]/(gamma(3.5)/2)
assert max(abs(radial(r)-f(r)) for r in np.geomspace(.001,8,80))<1e-11
for b in [.125,.25,.5,1,2,4]:
    I=8*pi*quad(lambda r:f(r)/r,0,b,epsabs=1e-12,epsrel=1e-12)[0]
    J=8*pi*quad(lambda r:radial(r)/r,0,b,epsabs=1e-11,epsrel=1e-11)[0]
    assert abs(I-J)<1e-9
    print(b,I,3*I/(14*pi))
```
Context on instantaneous vs sustained enstrophy growth: Ayala & Protas, JFM 2017, DOI 10.1017/jfm.2017.136. No dependence of proof on numerical data.

## Operations
Rechecked actual priority runs 49648202110/49648784770/49649696068/49654108754/49660793690: 14/10/17/12/1 successful jobs, same 54 unexpired artifact IDs. Orchestrator50194620391 (3 success,1 skipped,4 artifacts) and continuation50195476214 (1 success,2 artifacts), unchanged IDs from 60–61. Latest30 run list, active/queued zero; no new scoped log/ZIP to replay. Compared actual HEAD with previous b2c05718: three commits, changes to GLOBAL_SYNTHESIS, STATUS and material-tidal-pressure finding. New N112 frozen input pair ledger #416/7828647114: seven static nodes on existing archive, max pressure identity 1.2721e-12, antisymmetry 2.1744e-13, no new DNS, no spatial sign certificate, half .204 and pad160 incomplete; binary local/unavailable for independent replay. RHYTHM52 signed spherical pressure receiver includes nonzero interior dipole and both signs, distinct. No new compatible resolved late record archive found; historical CLOCK coverage incomplete, no verified uncovered dispatch. Native CORE/NEMESIS/NHC NOT_RUN. No new campaign, no changes to proof memory or schedules. Next: use actual signed reflected/symmetrized HH pair production rather than absolute increment surrogate on genuinely resolved completed ascents, with grid/dt margins; do not generate more static controls for this already identified obstruction. Global R3 OPEN.
