# GENESIS 0.22 — Junction Engine

Adds an opt-in exact spherical junction classifier to the cumulative 0.21 package. No full PDE collapse, quantum vacuum model, GitHub/native CORE integration, global horizon identification, or proof of stability. Model families were selected by the assistant, and the executable classifies the inputs. Reproduces known geometry, not a novel theory.

## Reproduce
From DRNAS_GENESIS_0_13, with Python 3, SymPy, NumPy and SciPy:

```
python benchmark_junction.py
python run_all.py junction example_junction.json
python run_all.py junction example_junction.json --audit certificate_junction.json
```

## Closed FLRW dust + Lambda control
Use G=c=1. s=sin(chi0) in (0,1), comoving boundary R=s*a. Interior v^2=lambda*a^2-1+mu/a, lambda=Lambda/3. Matching induced metric and angular extrinsic curvature to a static exterior f gives f(R)+Rdot^2=1-s^2. The comoving worldline is geodesic on both sides, radial acceleration is -f'/2. Matching to pure Schwarzschild with no shell would require M=(mu*s^3+lambda*R^3)/2, not constant on a nonstatic trajectory when lambda>0. With exterior Kottler f=1-2M/R-lambda*R^2, M=mu*s^3/2, the matching works. On outer bouncing branch a_b^3>mu/(2lambda), so R_b is greater than static radius (M/lambda)^(1/3) and f(R_b)=1-s^2>0. Thus with positive mass the boundary stays above the black-hole root throughout the outer branch. It may cross the cosmological root, not the black-hole root. For M=0 no black-hole root exists. This does not exclude other junctions or shells. 13 previously certified bounces x 6 s values =78 exact checks; no BH bounce in this family.

## Effective flat FLRW control (known quantum OS geometry)
Assume a comoving boundary R and radial law Rdot^2=2M/R-C/R^4 with M,C>0; geometrized M length, C length^4. Induced metric and extrinsic curvature match to special-static exterior f=1-2M/r+C/r^4, radial geodesic energy E=1. Local matching on both sides of bounce and across regular coordinate patches, not a global causal construction. R_b^3=C/(2M), Rddot_b=3M/R_b^2>0. The polynomial r^4-2Mr^3+C has its positive minimum at 3M/2. Two distinct positive roots iff C<27M^4/16; equality double root; otherwise none. At two distinct roots R_b<r_inner<r_outer. The term C/R^4 is assumed, not derived from nonlocal vacuum memory. See quantum Oppenheimer-Snyder literature, e.g. https://doi.org/10.1140/epjc/s10052-024-12832-4 (inner horizon instability), https://doi.org/10.1140/epjc/s10052-025-14410-8 (related matching).

Effective Einstein stress inside: rho=3(2M/R^3-C/R^6)/(8pi), p=-3C/(8pi R^6). rho'+3(rho+p)/R=0. Exterior radial pressure equals interior pressure at surface. At bounce rho=0 and rho+p<0: effective NEC violation, even though bare dust can have positive density. K_int=60C^2/R^12-96CM/R^9+60M^2/R^6; K_ext=468C^2/r^12-240CM/r^9+48M^2/r^6. Both bounded on their retained domains R>=R_b and r>=R(t), not an unrestricted regular exterior at r=0. Inner horizon instability is a serious open issue here. No claim that a signal escapes the original exterior or that real collapse follows this geometry.

## Results
99 exact classifications and root-isolation audits: 78 closed controls; 12 two distinct horizons, 3 extremal, 6 horizonless effective examples. 99 modified verdicts rejected. Seven symbolic matching/conservation controls, 12 pairs of numerical integrations to the bounce with DOP853 and Radau. Max absolute first-integral residual 2.533e-10. Previous constraint example audit repeated. Root classification only is certified, not a numerical or physical stability theorem. Auditor uses SymPy exact rational root isolation; symbolic equations and analytic derivation are separately documented. See junction_results.json.

Next: perturb inner horizon and test mass inflation, then attempt a dynamical causal exterior; do not label this a solution to singularities.
