# V3 exact frozen residual mismatch audit — periodic fields only

Frozen IDs `generic_rank3_37` and `generic_rank3_52`, authoritative exact coefficient SHA respectively `64b5bb184ebbc8e37f9ad08219573e0f706110689a36ce4003704b33570ef598`, `c7f95c1e6b1196ae253fc561550eb0120bc04f3570a09d3a49c276e73d0a8fb5`. The two fields had all four positive-viscosity empirical V3 interval discrepancies in the pinned independent comparison; the signs matched there but empirical radii were not rigorous.

## Identity and exact factorization

With normalized torus average, `rho=|ω|²/Z`, `d=|∇ω|²/Z`, `r=rho+1/16`, define the unscaled actual V3:

\[
v_A=4\langle d(\Delta\rho/r-|\nabla\rho|^2/r^2)\rangle,\quad
v_B=-4\langle\nabla d\cdot\nabla\rho/r\rangle.
\]
The exact identity \(v_A=v_B\) follows from \(\Delta\log r=\Delta\rho/r-|\nabla\rho|^2/r^2\) and periodic integration by parts. A second independent mathematical form is \(v_C=4\langle\Delta d\log(r/\epsilon)\rangle\), by two integrations by parts and the exact zero mean of \(\Delta d\). All three continuum values coincide on these smooth periodic finite Fourier fields. This is not a statement of numerical equality of quadrature values.

The exact finite Fourier maps of rho, d, grad rho, grad d, lap rho, and the composed signed numerators \(d(r\Delta\rho-|\nabla\rho|^2)\), \(-\nabla d\cdot\nabla\rho\) are formed with rational complex convolution before any float conversion. The code checks reality symmetry, \(\langle\rho\rangle=1\), \(\langle d\rangle=A/Z\). The viscosity factor multiplies the final interval exactly as \(V_3=\nu^2 v\) for the frozen coefficients, not the floating-point intermediate. Euler \(\nu=0\) is the exact zero without dividing by zero.

## Tail certification

For the real interval \(r\in[a-b,a+b]\), write \(S=\sqrt{a^2-b^2}\), \(q=b/(a+S)<1\). Use outward rational \(S\) lower, \(q\) upper. Chebyshev tails for \(1/r\), \(1/r^2\), and log are \(\delta_1\le2T_0/S\), \(\delta_2\le2aT_0/S^3+2T_1/S^2\), and \(\delta_{\log}\le2T_0/(m+1)\), where \(T_0=q^{m+1}/(1-q)\), \(T_1=q^{m+1}((m+1)/(1-q)+q/(1-q)^2)\). The inverse-square bound is the derivative tail with fixed b. Exact support controls each rectangular trapezoid on either fixed shift; constant mode and nonnegative squared-polynomial moments are integrated exactly. Cauchy and positivity provide \(C_1\ge\|d\|_2\|\Delta\rho\|_2\), \(C_2=\langle d|\nabla\rho|^2\rangle\), \(C_3\ge\|\nabla d\|_2\|\nabla\rho\|_2\). Grid minus continuum tails are bounded by \(8(C_1\delta_1+C_2\delta_2)\) and \(8C_3\delta_1\). For double IBP, replace the first by \(8\|\Delta d\|_2\delta_{\log}\).

An independent one-axis complex strip uses exact cosh majorants: \(\Re\rho(x+i\eta e_j)-\rho(x)=\sum_k\widehat\rho_k e^{ik\cdot x}(\cosh(k_j\eta)-1)\), taking real parts as needed. Exact sum of coefficient complex L1 bounds times positive cosh Taylor tail ensures \(\Re r\ge\kappa\epsilon\), so all rational/Log analytic branches regular. Combined signed numerator polynomials are evaluated in the envelope only after exact convolution. Strip modulus bound M_j yields one-axis shifted trapezoid error \(2M_j/(\exp(\eta_j N_j)-1)\), summing by tensor telescoping; positive Taylor lower bound on exp gives rational outward estimate. Candidate mesh optimization may use float proposals but final inequalities exact.

## Error ownership and gates

Fixed cap \(256^3\), unchanged from preceding experiments. Strict unscaled per-route allowable analytic error \((10^{-10}/32)/(10^{-2})^2=1/32000000\). If strict plan exceeds cap, the explicitly separate diagnostic budgets \(10^{-3},10^{-1},1,16\) *cannot* produce PASS. Only sign/magnitude evidence if the actual resulting interval excludes zero; no resource overflow. IEEE outward interval arithmetic independently evaluates actual Fourier jets on both unshifted and half-shift grids using rational trig bounds, basic arithmetic nextafter widening, pairwise outward sum, and for log form range-reduced atanh series. Analytic quadrature error is added separately. Final stricter original ABS guard \(10^{-10}\) on the interval difference, not larger REL tolerance. No old FAIL row deleted or promoted by numerical success of a workflow. Strict continuum numerical certificate is conditional on the explicit IEEE arithmetic implementation assumptions.

Initial direct A/B exact plan run `52195471129` completed and is explicitly ABSTAIN: strict grid products exceed one billion points, even declared diagnostic16 requires >99 million points, neither evaluated. Exact arithmetic and original mismatch information remain in repository/artifact pins. Double-IBP is a separate analytical attempt and cannot erase the original absence of direct-form numerical certification. No `¾D₃` expenditure; no general continuum ℝ³ regularity claim.