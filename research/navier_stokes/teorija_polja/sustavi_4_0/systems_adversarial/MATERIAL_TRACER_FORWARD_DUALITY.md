# DRNAS — forward material tracer duality
30 December 2026. **Exact continuum duality and manufactured numerical regression. Global regularity OPEN.** Follow-up to 5272077 and 8f1ca541. No new reserve, no use of protected 3/4 D3.

## 1. Six scalar arrays suffice for the complete (not annular) material pressure ledger
On the actual smooth NS history put L=∂t+u·∇−νΔ, e=|u|²/2. Solve the six passive scalar transport-diffusion equations concurrently with the SAME flow:
LP=−u·∇p, LD=ν|∇u|², LA=0, LV=0 (three components).
At initial time a: P=D=0, A=e(a), V=u(a). No stretching term in V. Exact energy e=A+P−D and momentum L u=−∇p. For any cut b and any smooth nonnegative terminal detector f with mass m>0, w is the actual backward adjoint with terminal f. Integrating the adjoint pair produces
< f,P(b)> = −∫<w,u·∇p>, <f,D(b)>=ν∫<w,|∇u|²>,
<f,A(b)>=<w(a),e(a)>, <f,V(b)>=<w(a),u(a)>.
Hence the full centered pressure is exactly
Q_b = <f,P(b)> − (|<f,u(b)>|²−|<f,V(b)>|²)/(2m).
This is the actual history-dependent adjoint covariance, not an instantaneous surrogate. Independent residual <f,e(b)−A(b)+D(b)−P(b)>=0. Six arrays independent of center and cut; no dense velocity archive or repeated adjoint needed for Q_b. Use same volume weights, pressure and viscosity. Sources remain signed.

## 2. Discrete correctness gate
For a scalar affine step q_{n+1}=A_n q_n+s_n, λ_n=A_n^* λ_{n+1}. Direct source injection is paired with λ_{n+1}; multistage schemes require transpose weights of each stage, not one guessed weight. For Heun with native transport operators L0,L1 at two actual stage times,
w1=λ_{n+1}, w0=w1+h L1^*w1,
λ_n=w1+(h/2)(L0^*w0+L1^*w1).
Source contribution exactly h(<w0,s0>+<w1,s1>)/2.
This is simple linear algebra even when the spatial stencil does not preserve continuum product rules.

The discrete bulk subtraction also needs physical consistency, not just transpose accuracy. If sampled momentum satisfies u_{n+1}=A_n u_n+s^u_n+r^u_n (actual pressure injection s^u_n, retained defect r^u_n), define M_n=<λ_n,u_n>. Exact discrete telescoping gives
B_{n+1}−B_n = [(M_{n+1}+M_n)/(2m)]·<λ_{n+1},s^u_n+r^u_n>.
Thus subtracting the endpoint bulk energy exactly also subtracts the numerical momentum-error contribution. Audit it, and do not call endpoint subtraction equal to stage-covariance pressure unless tested. Optional three passive pressure-impulse scalars give full terminal momentum residual; the six-array energy/pressure ledger is unchanged. For GPU MAC cell-centered fields, reconstruction and product-rule errors must be recorded. Check time refinement separately from space. 

## 3. Executed independent regression
Source: material_tracer_duality_regression.js (commit 44d063010725a65103126a2f2da336e9d60f45ec). A smooth analytic unforced periodic NS trajectory, extruded decaying Taylor–Green, ν=.5, plus Galilean translation (.2,−.15,.1). Solve six passive scalars by conservative centered face flux and diffusion with Heun on the analytic drift sampled at both stage times. Independently scatter the spatial transpose and reverse the exact step map. This is a manufactured exact smooth NS history, NOT the native Vulkan 3D shear run. Uses two cuts, nonconstant positive detector moved with the boost. Terminal t=.4, volume/mass normalized values:
| N | Q/m base | Q/m boosted | difference | base energy defect/m | base momentum defect/m | base endpoint-vs-direct-stage covariance defect/m |
|---:|---:|---:|---:|---:|---:|---:|
|8|.000802959614|.001632544133|.000829584519|9.46067e−4|.00359156|.000287502|
|16|.000503326527|.000704389103|.000201062576|9.58890e−5|.000881797|.000070907|
|32|.000428926691|.000478682328|.000049755637|1.25332e−5|.000218793|.000017694|
|64|.000410113842|.000422520101|.000012406260|2.42389e−6|.000054592|.000004423|

Across all 16 cut/boost/grid combinations the largest mass-normalized forward-vs-transpose mismatch was 2.63e−15 (P,D,A,V). This confirms discrete duality only. At N64, raw pressure/m changes from −.000489034197 to +.000365006739 under the boost; centered work approaches the same value at a rate consistent with spatial second order, not exactly on a finite mesh. The largest boosted final stage covariance discrepancy at N64 is 1.65662e−5, not silently eliminated. The defects are meaningful and must appear in every actual MAC audit. Two cut times are approximate half-time and exact final t=.4; compare only matched final times across N. Test logs computed by executing the supplied JS code.

## 4. The open annular interaction is NOT automatically recovered
The core mean c_R(t) in 8f1ca541 depends on the backward weight at every intermediate time. The six tracers recover the complete material centered work but not the instantaneous quotient/covariance in a moving restricted core. Retain the exchange contribution; choose fixed terminal x*,b and do targeted actual backward replay using accepted native stage trajectories (restart checkpoints). Never infer the annular price from sparse saved fields or a different center. No new numerical 64³/96³/128³ refinement or continuum PASS is claimed by this regression. Production implementation should use its real integrator's discrete adjoint and the stagewise local energy and momentum residuals, not overwrite the original velocity solver.
