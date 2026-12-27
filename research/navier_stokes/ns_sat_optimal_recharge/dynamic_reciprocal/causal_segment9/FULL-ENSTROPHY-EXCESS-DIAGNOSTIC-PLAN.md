# Full physical enstrophy-excess diagnostic (prepared, not yet executed)

For a smooth unforced field, e=|omega|^2/2, s=omega·S omega,
(D_t−nu Delta)e=s−nu|grad omega|^2.
For fixed lambda and epsilon>0 use C2 Phi(e):
z=clip((e−lambda)/epsilon,0,1),
Phi=epsilon(z³−z⁴/2)+(e−lambda−epsilon)_+.
Phi'=z²(3−2z), Phi''=6z(1−z)/epsilon (endpoint values zero).
Then D_t Phi = Phi' s−nu Phi'|grad omega|²+nu Delta Phi−nu Phi''|grad e|².
Thus integrated over the native periodic domain, d/dt mean Phi =
mean(Phi's−nu Phi'|grad omega|²−nu Phi''|grad e|²).
The transport term −Phi' u·grad e integrates to zero. The *alternative* direct diffusion integral mean(nu Phi' Delta e) equals −nu mean(Phi''|grad e|²). These are the same contribution, never added or budgeted twice. Pointwise positive and negative diffusion are separately measured before summing, as are signed Eulerian advection and pointwise advective redistribution. Hard threshold mean(1_{e>lambda} nu Delta e) measured separately; for regular level sets it is the signed inward superlevel flux −nu/|domain| integral_{e=lambda}|grad e| dS. Hard-mask quadrature is numerical and may be slow to converge. No claim that local positive diffusion is new production.

Thresholds PREDECLARED absolute lambda=(2500,10000,40000,160000,640000), epsilon=lambda/8; identical across all lanes and times. No moving mask threshold derivative (lambda'=0). If using variable lambda later, -lambda' Phi' with fixed epsilon is required; variable epsilon brings another parameter derivative. Actual material crossing of levels is not a tracked particle history unless dense material trajectories are available.

Grid evaluates every original retained Fourier mode, derivative components, full physical contractions; threshold functions are nonpolynomial and not alias-free on any single finite grid, so grid refinement independent of native N384-dt/2 and N448 controls is required. Native and padded grids (N384→512 or640, N448→600 or750) proposed; exact cubic global P/gradient checks verify normalization and full-mode reconstruction. Compare actual endpoint difference of Phi with signed trapezoid of storage_rhs on same matched history; compare direct physical material RHS, integrated spatial diffusion and boundary cost. Native Galerkin projected flow is not exactly continuum evolution of the full polynomial, so residual includes truncation/projection and time integration, not only quadrature. Sparse snapshots cannot resolve crossing histories, arbitrarily short episodes or migrations along individual particles. No new budget expenditure.

File full_enstrophy_excess.py is prepared, no result claimed. Wait for current full R2 and continuation jobs to finish, then pin .08835/.08845 matching accepted artifacts in dedicated workflow if resources allow. Keep all original hashes and no cutoffs/reset. 
