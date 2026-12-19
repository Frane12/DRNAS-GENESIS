# CROSS-JOINT40 — LOCAL38 + DUAL38 + ADAPTIVE39
14 December 2026. Branch-scoped synthesis; R³ regularity OPEN.

## Exact adaptive residual
For solenoidal smooth fields, N(a,b)=-P[(a·∇)b]. With a the heat solution, b_t−νΔb=N(a,a), v=a+b, c_t−νΔc=N(v,v)−N(a,a), w=v+θ(t)c:
f_w=R0+θR1+θ²R2+θ'c,
R0=N(a,a)−N(v,v), R1=N(v,v)−N(a,a)−N(v,c)−N(c,v), R2=−N(c,c).
For Galerkin-generated b,c use their original projected sources in R0,R1 and keep all quadratic output modes in the residual, including outside retained support. q=(1,θ,θ²,θ'); ||Λ^j f_w||²=q^T G_j q, G_j Gram of all four components. Do not drop θ'c or its signed cross terms.

θ uses C¹ cubic smoothstep through five knots in [0,1] at 0,.0625,.125,.1875,.25. Optimize integrated squared H¹ residual using reference data only, compare constant and dynamic candidates. The experiment uses 8-point Gauss quadrature of the polynomial formed with linearly interpolated sampled Gram; this is not a continuous-time interval enclosure. Actual Galerkin solution used only after fitting. Retain all errors and both paths.

## LOCAL38 connection
Z=||∇u||²/2; Z'=P(u)−ν||Δu||², P(u)=−(4/3)∫tr(S_u³). Let e=u−w, M=||S_w||₃, ε=||S_e||₃, B=||Δw||₂, z=||Δe||₂. The traceless symmetric cubic expansion and Hölder give
|P(u)−P(w)|≤C=4/(3√6)(3M²ε+3Mε²+ε³).
Hence
L=P(w)−C−ν(B+z)² ≤ Z' ≤ P(w)+C−ν(max(0,B−z))²=U.
Use independently certified reference budgets and error tubes for ε,z before assigning interval signs. Integrate with continuous carried-error bounds (no reset). At C¹ knots include piecewise second derivative terms for curvature. The LOCAL38 Turn initial condition differs from DUAL38 seeds; never transfer its crossing time to another trajectory.

## Executed observations
LOCAL38 rates run 49233854612 and curvature run 49234092204: archived rational exports reclassified using exact Fraction arithmetic. Turn-320-60: positive 334, negative 265, unknown 1 of 600; t in [167/10000,67/4000]. Turn-192-60 max Z'' upper -27183154446726242103039/5000000000000000000000 through 9/500; conditional uniqueness if original interval premises hold. This rechecks exported classifications, not every original PDE premise.
DUAL38 run 49233989543 artifacts 16725958139 and 16726680252: four local full retained periodic NS replays, N32, T=.25, seeds381,382, ν=.03,.01. Fit on 80 steps, validate frozen coefficients on 160 steps. No spatial refinement in JOINT40 (DUAL38 earlier refinement is separate).
Seed381 constant→smooth H¹ residual RMS at 160 steps 1.95305642→1.84931212; actual H¹ error RMS .15020637→.16891506; final error .36217845→.36612810.
Seed382 constant→smooth H¹ residual RMS 50.33694224→45.47681454; actual error RMS 3.57434978→3.82658190; final error 7.69145066→7.61972921.
At 160 steps, sampled signed enclosure with measured numerical errors (oracle diagnostic) identifies 13+3 negative samples, zero positive; actual negative 19+3, positive 22+38. Not interval certificates. Gram relative discrepancy <1e-15, Betchov discrepancy <6e-14.
Dynamic residual improvement does NOT imply improved actual error RMS. Keep constant and dynamic candidates. Select future reference by certified carried-error budget, not by hidden exact truth. Next: derive rational/interval bounds for G(t), including θ'c and all signed cross terms, propagate error, then check L/U and curvature on the same initial datum. No new native CORE run or general R³ theorem.

## Reproduction
Source joint40.py.gz decompresses to Python script SHA256 47881f18daaf86f8e8379f8b5b25100b9f4021a0fe5caeeba5c1a33c01073856.
Download original DUAL38 artifact ZIPs from run 49233989543, save to github-actions-artifact-ID.zip. Python 3, numpy, scipy.
Run:
gzip -dc joint40.py.gz > joint40.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python joint40.py --artifact /path/to/github-actions-artifact-16725958139.zip --steps 80
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python joint40.py --artifact /path/to/github-actions-artifact-16725958139.zip --steps 160 --fixed joint40_381_32_80.json
For seed382 use artifact 16726680252 and --fixed joint40_382_32_80.json. See evidence/CORE-CROSS-JOINT40/summary.json.
