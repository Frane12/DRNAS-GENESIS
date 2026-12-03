# IRS-09: adaptive H1 cap and spectral dissipation reserve

Same normalized unforced mean-zero incompressible periodic Navier–Stokes, ν=1, as IRS-08. Let X=||∇v||₂, Y=||Δv||₂ for the error v=u-U relative to the exact finite Fourier reference U. Keep the IRS-08 linear and residual estimates G and F, including the exact transport cancellation.

For a nonnegative integer M split at |k|∞=M. Cauchy–Schwarz gives
||v||∞ ≤ A_M X + B_M Y,
where A_M² is the finite sum of |k|⁻² over 0<|k|∞≤M and B_M² bounds the sum of |k|⁻⁴ over |k|∞>M. For M≥1 use B_M² ≤24/M+2/(3M³), by the exact cube-shell count 24n²+2 and integral comparison. For M=0 take A_0=0, and compute B_0 via the finite cube of radius 8 and that tail. Every finite positive shell contribution is rounded upward; square roots are rational upper bounds. No actual modes are discarded.

The nonlinear self term is bounded by A_M X²Y+B_M XY². On an interval with X<q and B_M q<1, let s=1-B_M q. For M>0 choose d=s/2 and use Young's inequality A_M X²Y≤dY²+A_M²X⁴/(4d). Hence
X X' + dY² ≤ (G + A_M²q²/(4d)) X²+F X.
For M=0 take d=s and extra rate zero. Poincare Y≥X yields X' ≤ (G+extra-d)X+F, interpreted by norm regularization at zero. Let m≥∫F and g≥∫G on [t,end]. Then the peak bound is (x+m)exp(g+extra·dt); the endpoint bound is (x exp(-d·dt)+m)exp(g+extra·dt). These bounds follow from variation of constants with nonnegative F,G and positive reserve d. Strict peak<q closes the entire interval by continuity. The endpoint feeds the next interval, allowing q and M to change. All exponentials and bounds use outward rational arithmetic. On the infinite tail require M=0 and use the finite integral bound (x+m)exp(g)<q, discarding the favorable decay.

Candidate sets are bounded, not exhaustive. The search chooses an accepted row with smallest endpoint bound. Independent replay reconstructs the Fourier reference, residual, every interval, and the supplied cap/split choices, checks positive dissipation reserve and strict peak, and requires full coverage including infinity. Existing IRS-08 proof routes and default scheduling are unchanged. A prefix is a sufficient conditional bound on the covered interval, not an accepted global certificate. UNKNOWN is not blowup. The small scaled controls do not imply regularity of the original input.

The proof of the inequalities is analytic; passing implementation tests are not independent mathematical peer review. The new method is an opt-in candidate until CI and replay pass.
