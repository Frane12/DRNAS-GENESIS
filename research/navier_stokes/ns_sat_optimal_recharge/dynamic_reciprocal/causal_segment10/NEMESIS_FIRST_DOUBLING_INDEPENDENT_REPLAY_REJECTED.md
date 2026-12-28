# NEMESIS exact-lattice first-doubling replay — spatially REJECTED

Run [52278635712](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52278635712). All three native jobs and matcher executed successfully, but **strict matcher gate=false**. No complete accepted first-stage numerical certificate. No second record launched. Original failed/known-broken run52278529770 was cancelled and remains archived. The three independent t0 replays preserve their own histories, do not splice control lanes, and use the exact structural Fourier lattice proven in the admission.

All N48 independent full-native equivalence preflights: reachable nonlinear relative error max 5.23e−16; unsupported lattice outside max2.56e−16. The exact initial data are U0=100.010016, Z0=M=1348.250064, ν=10⁻⁸, periodic normalized volume.

## Actual native first numerical record data (not continuum first passage)

| Quantity | N192 dt=5e−5 | N192 dt/2 | N224 spatial dt=5e−5 |
|---|---:|---:|---:|
| Actual accepted steps to refined first sample crossing |1216|2432|1216|
| Refined right endpoint | .06079715863466385 | .060797158634660016 | .06079715862870339 |
| Z terminal |2696.500128121206|2696.500128121638|2696.500128300714|
| Max stage tail |1.1221720e−5|1.1221718e−5|7.182705e−7|
| Max stage CFL |.14692506|.07348439|.17024721|
| Endpoint I |1.8866162856386|1.8866162856389|1.8866162856353|
| All-step signed J |1.8866160299017|1.8866162217036|1.8866160298984|
| J−I |−2.55737e−7|−6.39354e−8|−2.55737e−7|
| δ |7.6756255007e−8|7.6756255007e−8|7.6756256941e−8|
| Θ |1.6610677001|1.6610675089|1.6610677041|
| P=MδΘ |.0001718982913868|.0001718982716021|.0001718982961258|
| AP |1.11785303e−7|1.11785294e−7|1.11785306e−7|
| M/P² |4.56275689e10|4.56275794e10|4.56275664e10|

N192 primary refined left .06079715862870339, Z=2696.5001278146556. This is a true numerical bracket from fractional actual RK4, not linear interpolation nor a continuous PDE first-passage proof. Both dt/2 and independent spatial runs start from t0, no late restart.

## Signed phase and temporal Gram, not the same mechanism

N192 primary old heat grad²=1348.2500405246972, regenerated grad²=2543.6305278556774, signed old/new interference **−1195.380440259168**, total terminal Z=2696.5001281212067. Both independent controls agree to shown digits.

Temporal regeneration is instead overwhelmingly constructive:
- primary diagonal Σ||∇g_i||²=2.91964232156 and signed pair interference +2540.71088553412;
- half-step diagonal 1.45982794899 and signed pair interference +2542.17069990716;
- N224 diagonal 2.91964232450 and interference +2540.71088552677.

Sum equals actual regenerated grad²; max temporal telescope absolute defect 3.64e−12 and old-cross defect 2.96e−12. Thus negative old/new phase alone does **not** make the actual temporal regeneration negative; refining dt repartitions temporal diagonal/interference while invariant total persists. Max full energy-neutrality error 4.55e−13; max low split error0, projected Gram residual2.05e−10 absolute, signed projected parts defect1.43e−14. No individual stock treated as new physical viscosity.

Actual low correction zero because fixed λ_L=1.68514 and Γ minimum nonzero λ=4, and zero mean remains exactly zero; no statement of universal low-flux vanishing. Old heat sector empty on finite support. Physical diagnostic transition λ≤M/U0 has signed injection .08538916, fresh larger λ has **+1.80122687**, not a general λ~M² extreme sector (empty here). Observed source <N,q> minimum19.5803 and maximum35.8861, all actual native samples positive. Sampled off-record variation is numerically zero to rounding; no assertion on continuum-time troughs.

Late C=1 actual numerical state by fractional RK4 from final accepted step left (not an interpolant): interval length5.50122111e−7, signed terminal endpoint contraction1.67874128e−5, fraction of I=8.89815961e−6, fraction of κ²=.00033235651. Phase selector margin **−.41420613**; proposed late selector does not activate. The signed contraction is from actual terminal Duhamel endpoint algebra evaluated on numerical states, not a rigorous time quadrature of the tiny late interval. This is an adverse example for proposed universal late localization, not a global regularity counterexample.

## Why the stringent gate fails

Both independent temporal comparisons and scalar signed quantities pass:
- N192 dt/2 vs primary homogeneous H² rel max2.70345171e−12, signed-summary relative1.15095520e−7, common moment rel3.12368178e−13.
- N224 vs primary scalar signed-summary rel2.75670701e−8 and moment rel2.50212114e−8 PASS, **but actual homogeneous H² spatial relative max4.05801584e−4 > 1e−6 FAIL**.
- Spatial H² rel already2.290064955e−6 at .045, 1.547621753e−5 at .05, 7.999171246e−5 at .055, 3.298403206e−4 at .06. A scalar moment PASS is explicitly not a substitute.

Native job elapsed seconds: primary145.01, half369.36, spatial335.40, bounded original protocol. All native selfgates true; global matched gate=false. Strict spatial rejection is preserved. No cutoff or threshold altered, no accepted continuum claim, no second record continuation before resource and spatial resolution review.

Raw original artifacts and ZIP SHA-256:
- N192 primary 18041624922: 3747c8cb34a369407c9f56f00a416b625b49c82380624146d9e183d9621c82ad
- N192 half 18044286165: effb95d4f1beac803ca7998a63e2849ba0e574e215cc1e8cd21e10b2e69676b6
- N224 spatial 18043188225: 1930eb89f2da69441b723cc513de36f6471aa32450ded76bd58ea5d504ab2668
- strict matcher 18043811997: 2ca2b21f58cc0398677adbaa82d2d9315b4377403ab77173685601670bdba2fa

All fields and all-step signed scalar histories are retained in these immutable archives for 30-day artifact lifetime. No overwritten unfavorable data. Source/run and raw full numerical summaries retained permanently in repository JSON. **GLOBAL REGULARITY — OPEN; ¾D₃ untouched.**
