# NS-GRAV-12 — evolution of pair geometry and approach rate

Continuation of NS-GRAV-11, using the same unified CORE, with independent local mathematical and numerical references. No new constitutive term, no universal regularity claim, no registered NHC receipt for this new portfolio.

## Exact pair law

For smooth incompressible periodic NS, D_t omega=S omega+nu Delta omega. Along two distinct particle paths X,Y with nonzero vorticity, set n=omega(X)/|omega(X)|, m=omega(Y)/|omega(Y)|, q=n·m. On intervals with a consistent direction lift, one may reverse m and its derivative to choose q>=0 (line angle). For |q|<1 set e+=(n+m)/sqrt(2(1+q)), e-=(n-m)/sqrt(2(1-q)); Sbar=(S_X+S_Y)/2; Gamma=e+·Sbar e+ - e-·Sbar e-; B=e+·(S_X-S_Y)e-. Define v_X=nu(I-n n^T)Delta omega(X)/|omega(X)| and similarly v_Y (with the same sign convention as m), V=m·v_X+n·v_Y. Then

q'=(1-q^2)Gamma-q sqrt(1-q^2)B+V.

Proof: n'=(I-nn^T)S_X n+v_X, likewise for m. Split S into mean and half difference. The mean contribution 2 n·Sbar m-q(n·Sbar n+m·Sbar m) equals (1-q^2)Gamma. The difference is -q(n+m)·(S_X-S_Y)(n-m)/2. No assumption on sign of Gamma, B or V. Degenerate q=±1 is treated by the original vector equations; q=0 can require a switch of lift. Exact rational algebra audit 1000/1000 passed locally.

## Sharp obstacle to automatic alignment

At t=0 use u=A(sin(kz),sin(kx),sin(ky)), k positive integer. At X=0 and two choices Y=(pi/(3k),0,0), Y=(pi/(3k),pi/k,pi/k), compute material derivatives using NS. Delta omega=-k^2 omega, so angular viscosity is initially zero. Both Y have |omega|=3Ak/2 and relative amplitude growth 2Ak/3-nu k^2. X growth Ak-nu k^2. The two q^2 derivatives are +20Ak/81 and -4Ak/9. Thus positive growth (A>3 nu k/2) does not force mutual alignment. These are legitimate smooth initial data, not a claim of their global evolution.

## Approach-versus-alignment law

Choose a locally consistent separation r=|Y-X|>0, sigma=r'/r=(Y-X)·(u(Y)-u(X))/r^2. For the acute line angle theta=acos(q), h=tan(theta/2), W=h/sqrt(r). For 0<q<1,

W'=-(Gamma+sigma/2) W+ (1+h^2)/(2 sqrt(r)) [q B-V/sqrt(1-q^2)].

If B=V=0, W(t)=W(0) exp(-integral(Gamma+sigma/2)). Thus under contraction (sigma<0), Gamma>=-sigma/2 is sufficient for W not to increase in this special case. In general the mismatch and viscous source must also be controlled. W is a geometric upper-bound diagnostic, NOT the signed Biot–Savart contribution or a direct measurement of growth.

For fixed 0<R<pi, |g|/sqrt(r)<=sin(theta)/(2 sqrt(r))<=W by NS-GRAV-11. A uniform bound on W for all nonzero target/source pairs at r<R and t<T implies the previous signed K_R is bounded, and since integral Z dt<=E(0)/(2nu), the previous conditional H1 continuation criterion applies. Uniform control is not proved, including pairs near zeros or changing lift; the all-pair bound is stronger than the weighted signed criterion. Related established literature: Constantin–Fefferman (1993); Beirao da Veiga–Berselli (2002); Grujic et al., Geometry of turbulent dissipation and the Navier–Stokes regularity problem (2021), https://pmc.ncbi.nlm.nih.gov/articles/PMC8065050/. No claim of novelty.

## Actual local finite-grid diagnostics

Reused NS-GRAV-10 spectral RK4 code (unforced, nu=.01, 2/3 dealiasing, dt=.04 and .025). Taylor–Green to t=6 and the same six smooth periodic vortex tubes to t=4. Sample integer times. Targets at or above 99th percentile of |omega| (ties included), sources at or above 90th percentile, six axis offsets of physical length pi/8 on each grid. Exclude q<=1e-8 and q>=.999999. Rates evaluated from resolved fields using the continuum material formula, not tracked trajectories or exact derivatives of the Galerkin-projected dynamics. Samples are correlated and thresholds can change counts with resolution.

case | N | sampled pairs | aligning and compressing | also W increasing
TG | 32 | 7742 | 696 | 106
TG | 48 | 28538 | 3697 | 704
tubes | 32 | 7886 | 1546 | 106
tubes | 48 | 26357 | 4470 | 331

Total 70523 sampled pairs, 1247 of 10409 simultaneously approaching and aligning have positive W rate. Both grids show the effect, but quantitative fractions, especially Taylor–Green, are not converged. Maximum algebraic q rate residual 9.46e-16 and W rate residual 3.89e-13. These residuals compare two algebraic evaluations, not PDE discretization error. No physical or empirical validation. All local runs were executed separately from the full installed DRNAS runtime.

## Unified CORE

python3 drnas.py --file research/ns_gravity/orientation_portfolio.json --seconds 180

Accept only actual scoped receipts, not these numerical or local algebraic results. Next derive Gamma evolution through D_t S=-S^2-Omega^2-Hess(p)+nu Delta S and the pressure Poisson equation, including nonlocal feedback, then investigate control of the signed criterion rather than imposing alignment. No merge before independent integrated testing.
