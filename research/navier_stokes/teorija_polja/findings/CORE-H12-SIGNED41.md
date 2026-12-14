# CORE H12 SIGNED41 — signed strain and continuous spatial bounds
14 December 2026. Targeted research; normalized unforced incompressible T³, not a global R³ result. Frozen H12 seed 417150, five conjugate pairs, K=6, ν=1/200, amplitude=2/25, T=50/9. Both original terminal donor thresholds 29/250 unchanged.

## Analytic comparison
A=-Δ, e=u-v, f=v_t+νAv-N(v), a=||e||₂, b=||∇e||₂, D=||Ae||₂. The reference v is continuous and piecewise cubic; the residual contains all convolution outputs. No resetting the error.
For S_w=sym∇w define g_minus=sup_x λ_max(-S_v), g1=(2/√6)sup_x||S_v||_F, m_minus=sup_x λ_max(-S_Av).
On the gliding smooth prefix:
a' ≤ (g_minus-ν)a+r0;
(b²)'/2 ≤ g1 b² + m_minus a² + (6/7)(bD)^(3/2) - νD² + r1 b.
The mixed identity is <Ae,DN(v)[e]>=-4∫tr(S_v S_e²)-∫eᵀ S_Av e. The trace-free matrix identity bounds the first term using the Frobenius norm; the second uses a one-sided eigenvalue bound. On a zero-mean periodic torus g_minus and m_minus are nonnegative. The implementation uses the previous valid norm/square alternatives and the viscosity split; the H1 proxy g is only a Frobenius-derived coefficient, not a bound for the full operator norm. The L2 comparison uses its separate signed coefficient.
For each of four time Bernstein controls, the signed spatial supremum is bounded using a fixed-point integer Fourier transform, explicit quantization/root/rounding allowance, integer Sylvester checks and the trilinear interpolation remainder π²/(2n²) Σ_k |k|² ||M_hat(k)||. Convexity extends the bounds to each full time cell. Floating eigenvalues propose a bound, not certify it. These premises/code need independent audit.

## Completed CI outcomes
[Run 49242077740](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49242077740) 5/5 execution success, including exact control. [Code](../evidence/CORE-H12-SIGNED41/signed41.py) · [CI summary and logged steps](../evidence/CORE-H12-SIGNED41/ci-summary41.json).

| Modes | Reference cells | Grid | Accepted cells | Equivalent original cells | End time | First failed cell |
|---:|---:|---:|---:|---:|---:|---:|
|320|256|32³|32|16|25/36|33|
|320|256|64³|33|16.5|275/384|34|
|480|256|32³|36|18|25/32|37|
|480|256|64³|37|18.5|925/1152|38|

Grid32 reproduces PHASE40 (identical reported JSON digests for the two reference configurations). Grid64 improves the reported prefix by half an original cell at both budgets. At 36/256 for the same weighted480 reference, b=.056897779201054974 vs PHASE40 .07604159994762866 (25.18% lower). At 32/256 for fixed320, b=.064778879867977 vs PHASE40 .10982336807031949 (41.02% lower). At cell36 of weighted480/grid64, the g_minus, H1 proxy, H and m_minus ratios to the PHASE40 bounds are .9890328550, .8096518519, .9154097374, 1 respectively. The signed m bound does not improve there. Thus the main measured improvement is the tighter H1 deformation coefficient, not a general assertion that compression always dominates.
Best reported comparison: 37/256 = 18.5/128, t=925/1152 ≈ .80295139, 14.453125% of T. Terminal b=.07522505257606663. No terminal donor scores computed; no full H12 certificate. No new blind benchmark. Frozen HOLDOUT33 2/12; targeted full cases 6/12. Does not extend the LOCAL38 instantaneous Z' sign interval automatically.
Compared CI logs; full artifacts and code have not been independently replayed or externally audited. This is a research result, not proof admission.

## Next direction
The quartic radius term 27(6/7)^4 R^4/(256ν³) remains dominant as the error bound grows. Merely refining the grid or reweighting g is unlikely to close the remaining 85.55%. A targeted next comparison should preserve directional coercivity of the linearized dissipative operator, rather than bounding its strain and viscosity separately, and test a tighter nonlinear error tube with full residual. Keep the same initial field, horizon, donor tests and no error resets. R³ OPEN.
