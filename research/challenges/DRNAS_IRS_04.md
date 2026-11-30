# IRS-04: observation hierarchy and a finite reconstruction criterion

Research specification, not a proof of general Navier–Stokes regularity.

## Exact family and observation

On the normalized periodic three-torus with viscosity 1, use the 2D3C ansatz
u=(0,e^{-t} sin x,w(x,y,t)).
The horizontal shear is an exact solution, and the third component satisfies
w_t=Δw-e^{-t}sin(x) w_y. There is no z dependence. The evolution of w is linear for this fixed shear.

Let P retain only |k|²≤1. For every integer m≥1 take w_±(0)=±sin(-mx+y).
The initial modal magnitudes coincide, as do energy and enstrophy. Every time differentiation uses diffusion, which preserves k, or advection, which shifts k_x by ±1 and preserves k_y. Derivatives of the known e^{-t} factor do not add shifts. Thus the difference in P u^(j)(0) is zero for j<m. At order m there is a unique shortest shift path from (-m,1,0) to (0,1,0), with no intervening diffusion or reversed shifts. Its coefficient in the physical sine convention is ±(-1/2)^m; the complex coefficient at k=(0,1,0) is ∓i(-1/2)^m/2. Hence for each finite derivative order there is a pair of smooth, globally regular solutions with identical observations through that order but distinct next observable dynamics at a later derivative.

For a specified finite support m=1,...,M and known shear, take the imaginary coefficient of w^(j)(0) at (0,1,0) for j=1,...,M. The map T_M from hidden sine amplitudes to these observations is linear and lower triangular with nonzero diagonal (-1)^(j+1)/2^(j+1). This proves exact invertibility in this family, not a general unknown-flow inverse. Construct T_4 from exact Fourier basis probes, certify T_4^T T_4 positive definite through the existing math/NHC route, and test held-out amplitudes. The last diagonal entry of T_M^{-1} has magnitude 2^(M+1), so the inverse operator norm in raw unscaled Euclidean coordinates is at least that large. This illustrates conditioning for this observation convention only, not a universal noise bound.

## Permanent invisibility control

Replace w by ±e^{-16t}sin(-4x). Then advection is identically zero and P u_+(t)=P u_-(t) for every t≥0. The modal magnitudes agree. Consequently even the complete infinite low-mode time history is not injective on all smooth initial data. Additional spatial/phase observations or a restrictive prior are required.

The exact finite jet recurrence is D_(j+1)=ΔD_j+sum_(i=0)^j binomial(j,i) B(D_i,D_(j-i)), where B is negative Leray-projected advection. Use existing ns_fourier nonlinear and initial functions; do not truncate intermediate products. For the numerical limits in this campaign, test m=1,2,3,4,8 and invisible jets 0..8. The all-m argument above is analytic, not inferred by extrapolating these finite tests.

## Scope and next objective

An information hierarchy may reconstruct a particular restricted finite family, and still fail on more general data. Neither an invertible finite observation matrix nor a counterexample to low-mode observability proves blowup or regularity of general 3D NS. A transfer to gravity would require specifying the observable and the original spacetime dynamics and checking domain, coordinate invariance, injectivity and stability of reconstruction; this experiment supplies no such gravitational theorem.

For full 3D the next objective remains a uniform tail/continuation estimate with independent verification. Repeat the original unresolved stress datum without modifying it. No new solver module or physical law is installed.

Run through the existing unified controller:
```
python drnas.py --file research/challenges/DRNAS_IRS_04.json --seconds 390
```
The exact jet and rank comparisons are executed by the existing public-entrypoint integration test and reported separately from portfolio claims.
