# NS-SAT Optimal recharge: full-periodic dynamic verification

**Scope:** numerical, not a continuum theorem. Full unforced incompressible periodic 3D Navier–Stokes Fourier Galerkin evolution on [0,2π)^3, spatial mean inner products, float64. No CDCL. Initial conditions are exact rational Fourier witnesses; Fourier basis and exact viscosity are embedded in scripts. No forcing, no constrained support after initialization. For n gridpoints in each dimension, retain all |k_i| ≤ floor((n−1)/3), and compute rotational RHS Leray(u×ω) by pseudo-spectral quadrature (2/3 rule). RK4, stage quadrature of energy/J+. In diagnostics pad to n_pad=4 cutoff+2 to include **every** quadratic output of retained field. Tail D is fraction of dissipation on max_i |k_i| ≥ ceil(.8 cutoff); B_out is nonlinear output energy fraction outside retained spectral mask. Numerical controls are not certified error bounds.

Z=||ω||², E=||u||²/2, a=−Δu, b=Pσ(u×ω), P=<a,b>, D=ν||a||², H=P−D=Z'/2, m=Z/(2E), L=||b−2ν(a−mu)||²/(4ν), δ=4νL/||b||², J=∫H_+²/Z³ dt. The square identity H=B/(4ν)−νZ²/(2E)−L and E'+νZ=0 independently monitored. Absolute divergence diagnostic is ||div u||²/Z.

## Witness ID14
Static witness from ns_sat_optimal_recharge panel, ID14. Exact δ=402453349282914623043689271971428224431/2773563263615447183584948580226241405196. All 4 runs from identical Fourier coefficients, n=24/32/40 dt=.0002, and n32 dt=.0001 to t=.06. 
- Initial H=9289.796071, δ=.1451033602. H switches from +283.4827 at .018 to −254.0792 at .019, at all resolutions. δ first **improves** to .12256549 at .01 despite falling H, then worsens to .59654364 by .06 (n40). H at .06=−19180.08585. No sampled H-positive recharge after the crossing to .06.
- n40 final J=2.3642042431e−7, E loss 688.42495465 (E0 3237.620453). Max tail D=9.15e−8, B_out=1.54e−9. n24 terminal tail D=.00637 is an underresolved comparison; use n40 and n32 for inference. n32 dt/2 vs n32 max common sample absolute differences H=2.39e−8, δ=7.1e−13, J=6.38e−15. n40 vs n32 dt/2 max H abs=1.25e−5, δ abs=4.67e−8. Energy balance residual <1.2e−13 relative.
- Three-point forward derivative from n32 dt=.0001: H'≈−427991.315, δ'≈−4.663394765, agrees with exact static tangent H'=−427988.39155, δ'=−4.66339652418 (finite difference discrepancy expected).

## 16-positive-mode witness
Exact ν and x/1000 basis encoded; original δ=4.85628399566e−5 and H/P=.02293988. To reduce stiffness scale u and ν by α=10^−4, so u_s(x,t_s)=α u(x,α t_s), same periodic domain, no physical parameter manipulation beyond exact amplitude/time symmetry with ν transformed. H_s=α³ H, E_s and Z_s=α² originals; δ,r invariant, J_s=J_original/α.
- n40/n48 dt=.001, n40 dt=.0005, run to t_s=.1 (original time .00001). All show δ falls slightly to 4.834250394e−5, H remains positive 7.025936509e−5→6.996689226e−5. No crossing or recharge on this short interval. E loss=.0000906810 of E0=2.460709653; J_s=9.858634973e−13.
- n48 max tail D=3.47e−22; common-sample H,δ agree across refinements to ~1e−15 absolute. Initial near-optimal alignment persists over verified horizon, and improved alignment does not imply H growth. This short interval cannot settle cumulative repeated feeding. Longer continuation is a separate numerical check, not claimed here.

## Reproduction
```
python id14.py 24 .0002 .06
python id14.py 32 .0002 .06
python id14.py 32 .0001 .06
python id14.py 40 .0002 .06
python witness16.py 40 .001 .10
python witness16.py 48 .001 .10
python witness16.py 40 .0005 .10
```
The half-step 16 archive has common reporting cadence .002 (first 2 steps also included), all else equal. NumPy 2.3.5, SciPy 1.17.0. Short results show actual full-field geometry evolves, and H decreases while δ also declines initially; it is not valid to infer a universal positive lower bound on δ or monotone alignment degradation. Neither one observed crossing nor one near-optimal short trajectory proves global regularity, arbitrarily many recharges or cumulative control.
