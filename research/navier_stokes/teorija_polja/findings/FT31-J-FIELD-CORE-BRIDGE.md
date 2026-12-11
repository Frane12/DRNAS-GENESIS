# FT31-J — full NS field bridge, alternative tube estimate and reversal diagnostics
11.12.2026. Research-only continuation of FT31-I and #372. Based on the 14-page DRNAS_Rupe_i_plan_dovrsetka_teorije_2026-12-11.pdf priorities: analytic adapter, third reversal, critical renewal budget. Latest inspected commit a71e2f0453d98b1470205938376656353f3eb400 (LERAY-03). #372 and #373 exact-head workflows reported completed/success, PRs remain open. No automatic theorem admission; no main/runtime/schedule mutation. R3 UNKNOWN.

## Analytic bridge (smooth divergence-free R3, unforced, physical Lebesgue norms)
Set G=||grad u||_2^2, P=||Delta u||_2^2, I(u)=integral omega.S.omega, G'/2+nu P=I(u). Orthogonal Fourier cylinder projection v=Pi_{kappa,e}u, w=u-v. Hence G=Gv+Gw, P=Pv+Pw. All estimates at each instant; no derivative of a moving projection.

Write I(u)=-sum_{ijk} integral (partial_k u_i)(partial_i u_j)(partial_k u_j). The difference I(u)-I(w) is the telescoping cubic sum with factors (v,u,u), (w,v,u), (w,w,v). Integrate the derivative on v by parts in each:
1. First term yields integral v_i (partial_i u_j) Delta u_j; the additional (v.grad)|grad u|^2/2 integrates to zero.
2. Second yields integral v_j (partial_k w_i)(partial_ik u_j); divergence w cancels the other term.
3. Third yields integral v_j [(Delta w_i)(partial_i w_j)+(partial_k w_i)(partial_ki w_j)].
Cauchy gives
|I(u)-I(w)| <= V [sqrt(GP)+sqrt(Gw P)+2 sqrt(Gw Pw)] <= 4 V sqrt(GP),
V=||v||_infty, using ||Hess u||_2=||Delta u||_2. The previous cubic estimate |I(u)-I(w)|<=3 L G with L=||grad v||_infty (Frobenius supremum) is retained. For 0<delta<1, Young gives cross <=delta nu P+4 V^2 G/(delta nu). Set mu=(1-delta)nu. Thus G'/2+mu P<=I(w)+4 V^2 G/(delta nu).

Under the unitary Fourier convention, Cauchy with a+b|xi|^2 and the transverse disk gives integral_tube (a+b|xi|^2)^-1 <= pi^2 kappa^2/sqrt(ab). Optimize a||u||_2^2=bG: V^2<= kappa^2 sqrt(2 E G)/(4 pi), uniformly in axis. Energy law implies integral_0^T V^2 dt<=kappa^2 E0 sqrt(2T/nu)/(4pi). Valid on every smooth prefix; this coefficient is genuinely a priori for fixed kappa. Do not send kappa to infinity.

## Exact high remainder envelope
With homogeneous Sobolev constant Cs, I(w)<=min(Cs ||w||_3 P_w, Cs^(3/2) G_w^(3/4) P_w^(3/4)), by integration by parts and Holder/interpolation. Let a=Cs^(3/2) Gw^(3/4), beta=Cs||w||_3/mu. For a>0 substitute z=mu P_w^(1/4)/a. The normalized quantity min(beta z^4,z^3)-z^4 attains max 0 for beta<=1; (beta-1)/beta^4 for 1<beta<4/3; 27/256 for beta>=4/3 (elementary monotonicity on either side of z=1/beta and derivative z^2(3-4z)). The zero Gw case is trivial. Therefore
2I(w)-2mu Pw <= 27 Cs^6 Gw^3 Psi(beta)/(128 mu^3),
Psi as in FT31-I.
Keep low dissipation rather than silently deleting it. New conditional route:
G' <= 8 V^2 G/(delta nu) - 2mu Pv + 27 Cs^6 Gw^3 Psi(b/(1-delta))/(128 mu^3).
Old conditional route:
G' <= 6 L G -2nu Pv + 27 Cs^6 Gw^3 Psi(b)/(128 nu^3).
Here b=Cs||w||_3/nu. Combine by taking the pointwise minimum of the two RHS; divide by G only for G>0. The remaining high contribution requires an a priori integral bound on smooth prefixes. New estimate is an alternative, not a uniform improvement; larger beta and diminished viscosity can make it worse. No conclusion that integral is finite for arbitrary input. The R3 Sobolev bound cannot be used with volume-average T3 norms.

## New local full nonlinear DNS pilot
Original FT31-H analytic initial shape, 1% relative L2 perturbation, nu=.003, strict 2/3 cut, rotational projected RK4, T=.2. Three runs N24 dt=.0125, N32 dt=.0125/.00625, 9 observations and 81 tube checks (3 axes, kappa=1,2,4). The sampled initial data are independently projected at each N, not byte-identical spectral input. No observed violation of new cross bound; none of 81 new refined bounds smaller than the old bound using Fourier triangle envelopes. Max abs tangent-vs-centered-directional-F' defect 2.283e-9; shell G production sum defect 9.77e-15, energy nonlinearity defect 2.93e-16, spectral divergence 1.09e-19 (volume-average). At t=.2:
|N|dt|G|I|P|F|F'|
|--|--|--|--|--|--|--|
|24|.0125|20.52958029|-1.69044988|719.41909259|-3.84870716|17.18823233|
|32|.0125|21.45553417|-2.35322912|780.21399409|-4.69387111|19.02737092|
|32|.00625|21.45553595|-2.35322554|780.21413418|-4.69386794|19.02736774|
At endpoint N24->32 G difference 4.32%, I 28.16%, P 7.79%, F' 9.67%, denominators N32. Halving dt N32 changes G 8.31e-8, I 1.53e-6, P 1.80e-7, F' 1.67e-7 relative. Space not converged; no third reversal reproduced locally. All local calculations are floating point.

The tangent diagnostic is exact for the finite Galerkin ODE: N(u)=P_K P(u cross curl u); d=N-nu |k|^2 u; N'=P_K P(d cross curl u+u cross curl d); I'=<|k|^2 d,N>+<|k|^2u,N'>; P'=2<|k|^2u,|k|^2d>. Shell diagnostics use fixed physical cutoffs 4,8,16,24,32; no hidden N/4 changes. New CI targets N96 dt=.0125/.00625 and N128 dt=.00625 to t=9.5, saves non-overwritten checkpoints from 8.8 through 9.5. CI results not known when preparing branch. No full R3 residual or certified intersample root.

## Native Core scope
core_j.py submits four homogeneous rational implication tasks with expected two proofs and two countermodels (omitted high remainder, unjustified recovery of absorbed viscosity). NHC checked claims required, continuum_R3 must remain UNKNOWN. Independent rational sample checks of sharp envelope plus exact maximizers. Native status pending until actual job logs read; no proof memory admission. The affine proof only checks transfer of explicitly supplied PDE inequalities, not proof of those PDE premises. Next: read exact-head job artifacts; diagnose real third turnover with I', P', F', fixed-shell and high-transverse budgets; compare to the original branch. T08 A=.2, nu=.08 continuation and nonperiodic heat majorants remain separately open; do not claim new certified T>0.8 from this work.
