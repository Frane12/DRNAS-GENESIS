# NS-GRAV-05 — onset, peak and decay of a vortex

For the Gaussian/Burgers tube with constant nonzero circulation Gamma and viscosity nu>0, peak absolute axial vorticity W=|Gamma|/(pi*y), y=ell^2. The width identity y'=4 nu-alpha*y gives W'=alpha W-c W^2 with c=4 pi nu/|Gamma|. For W>0, growth is determined by alpha-cW. An extremum occurs at alpha=cW; this is an instantaneous balance, not a universal maximum.

## Finite strain pulse

Use dimensionless variables with c=1, p'=-p, alpha'=Kp-alpha, W'=alpha W-W^2, p(0)=1, alpha(0)=0, W(0)=1. Therefore alpha=K t exp(-t). The nonnegative orthant is invariant. R=alpha+Kp is nonincreasing since R'=-alpha. This is a prescribed finite strain reservoir, not a derivation of actual 3D fluid strain.

Let B=alpha-W. Then B'=alpha'-W B. At B=0 the sign of B' is exactly the sign of alpha'. An integrating factor shows at most one zero on each of (0,1) and (1,infinity). For K>e, W(1)<alpha(1)=K/e, by comparison with the constant upper barrier K/e and W(0)=1<K/e. Also B(0)<0 and eventually B<0 since W>=1/(1+t) and alpha decays exponentially. Hence there are exactly two extrema, a local minimum before t=1 and a local maximum after t=1. W<=max(1,K/e) globally. The reciprocal y=1/W satisfies y'=1-alpha*y; since integral alpha is finite, W tends to zero. W=0 is an invariant solution of the amplitude equation; a real sink needs a seed or other vorticity source (e.g. boundaries).

Local SciPy integration of y with rtol 1e-11 and max_step .02, with bracketing of alpha*y=1, gave K=4: min t=0.296017194774, W=0.880680328574; max t=1.674624852462, W=1.255154509532. At K=8: min t=0.134270290223, W=0.939197804107; max t=1.559799955685, W=2.622686477421. K=1,2 no extrema observed on [0,20]. For K=4, repeating with max_step .05 and .01 and rtol 1e-9 and 1e-12 gave agreement to about 1e-9. These are numerical observations, not certified error bounds.

## Counterexample and transfer

Positive viscosity alone does not give an absolute amplitude bound: externally imposed constant alpha gives W*=alpha/c, arbitrarily large as alpha increases. Further, for the reduced singular model u'=u^2, alpha=2u, W'=2uW-W^2, initial u=W=1, the exact solution W=u=1/(1-t) blows up. This imposed strain is not admissible as a global finite-energy NS counterexample. The ordinary 3D NS scaling also precludes a universal absolute amplitude cap independent of initial data.

At a smooth nonzero spatial maximum of |omega| in an incompressible viscous flow, let xi=omega/|omega| and S be the symmetric velocity gradient. The local magnitude evolution is
D_t |omega| = |omega| xi^T S xi + nu Delta |omega| - nu |omega| |grad xi|^2.
At a maximum set kappa=-Delta |omega|/|omega|+|grad xi|^2 >=0. The local growth balance is xi^T S xi - nu*kappa. Its sign is not predetermined by viscosity. A global estimate would require controlling this quantity at all evolving maxima, not fitting a pulse. For example, a uniform upper bound on the positive part of stretching along maxima that is time integrable on every finite interval yields a finite amplitude bound. Derive it from full NS, do not assume it. Compare with gravitational collapse using the evolution of compression and support, rather than transferring the Burgers amplitude equation to gravity.

## Execute existing unified controller

```sh
python3 drnas.py --file research/ns_gravity/lifecycle_portfolio.json --seconds 150
python3 research/ns_gravity/audit_lifecycle.py
```

The portfolio submits polynomial vector fields without a desired invariant, to the existing discovery and mathematical routes. The full DRNAS runtime and NHC verification have not been executed in chat; no claims about autonomous discoveries or full PDE global regularity. This is a draft research extension of the same PR.
