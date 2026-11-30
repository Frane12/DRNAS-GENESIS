# NS-GLOBAL-SYSTEM-05 — signed whole-field strain and accumulated gain

Unchanged unforced incompressible periodic 3D Navier–Stokes, viscosity 1, exact original IRS-08 input. Build on GLOBAL-04's weighted error tube. No claim of universal regularity, nor a new registered NHC certificate.

## Signed linear bound

Let S=(grad U+grad U^T)/2, s>=sup_x max(0,-lambda_min(S(x))) and h>=sup_x||Hess U||_F. With X=||grad v||_2, L=||v||_2, W^2=X^2+lambda L^2, the exact integration by parts in GLOBAL-04 yields linear growth <=2s X^2+lambda s L^2+h XL. This preserves the sign of the strain rather than bounding positive and negative eigenvalues symmetrically. The quadratic form in (X,sqrt(lambda)L) has largest eigenvalue
g_lambda=(3s+sqrt(s^2+h^2/lambda))/2 for lambda>0,
and g_0=2s+h by Poincare for lambda=0. This is a pointwise majorant of the full linear quadratic form, not its exact infinite-dimensional spectrum. The Hessian contribution still uses a norm bound.

## Certified spatial enclosure

The sine reference has coefficients i*b_k, with b_k real odd. S_hat=-(k tensor b_k+b_k tensor k)/2, real symmetric. Reconstruct the sum of the signed matrices on an N^3 torus grid before taking an eigenvalue bound. Rational Machin intervals enclose pi; Taylor polynomials with explicit factorial remainder and nearest rounding enclose every DFT root component within 1/R (R=2^22). Fixed-point integer separable DFT stages use checked int64 dot product envelopes and downward rounding. In complex modulus a root error is <=2/R, and a product of three roots differs by <=7/R. With M=2K+1 and Ssum=sum ||S_hat||op, coefficient rounding and three stage rounding errors per entry are at most (7 Ssum+2 M^3+4 M^2+4 M+2)/R. Round again to denominator T=2^10; add 1/T. Matrix operator error is at most 3 times entry error.

For each sampled symmetric matrix a common integer shift is checked using all three exact leading principal minors. Products are bounded by checked int64 envelopes. If the test would overflow, revert to the triangle bound. Between samples trilinear interpolation and convexity give a global error <=(2pi/N)^2/8 times the sum of the sup norms of pure second spatial derivatives. Bound that sum by sum |k|^2||S_hat||op. Use 22/7 as an upper bound for pi. Thus no spatial point is omitted. Exact shear, zero and rational x=0 controls test the enclosure, and the triangle bound remains a valid fallback.

Compute a signed enclosure at a time anchor every stride intervals; add the exact triangle bound on differences of constant Fourier coefficients and separately bound higher time polynomial coefficients. Integrate these monomial bounds; choose the minimum of the new signed joint estimate and the old valid GLOBAL-04 majorant. All acceptance arithmetic is rational. The previous adaptive cap, positive dissipation reserve, full residual including every generated mode, coefficient continuity and small H1 tail gate remain unchanged.

## Campaign

Compare original K=8 with several weights and two spatial grids; try K=10; compare reversed phase, small and exact shear controls. Log both signed and previous growth estimates on the same intervals, residual mass, last closed time and any failure. Retain coefficients for --replay. Primary goal: pass the previous t=105/1024 bound and approach the decaying region. Even a successful finite interval or a small-data tail certificate would apply only to the supplied data. Independent mathematical/code review and NHC integration remain outstanding. Universal R3/periodic regularity is UNKNOWN.
