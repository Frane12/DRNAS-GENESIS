# NS-GLOBAL-SYSTEM-07 — one global matrix–diffusion quadratic form

Follow-up to GLOBAL-06, which reached t=473/2048 for the original stress datum. Keep the original unforced, mean-zero, incompressible 2pi-periodic 3D Navier–Stokes equation, viscosity 1, and full residual. All universal regularity claims remain UNKNOWN.

## Analytic whole-space operator bound

Use the weighted error z=(vec(grad v),sqrt(lambda)v), W^2=int |z|^2, V^2=int |grad z|^2. The GLOBAL-06 real symmetric matrix A(x) represents the signed linear energy form, with its constant trace and integral null terms. We now use the remaining viscous reserve d directly in the same quadratic form:
Q_d(z)=int z^T A z - d int |grad z|^2.

For any smooth real periodic Fourier polynomial psi, set phi=exp(psi)>0 and beta=Delta psi+|grad psi|^2. Integration by parts gives
int |grad z-z grad psi|^2 = int |grad z|^2 + int beta |z|^2.
Consequently
Q_d(z)=int z^T (A+d beta I) z - d int |grad z-z grad psi|^2.
A uniform upper matrix bound gamma_d I >= A+d beta I proves Q_d<=gamma_d W^2. It applies to every frequency and all smooth periodic z. No finite projection of the unknown error is needed. The constant null terms still integrate to zero for the physical solenoidal error. This is a sufficient upper bound on the quadratic form, not the exact spectrum of the PDE generator.

For d=0 use GLOBAL-06 gamma. Also Q_d<= (gamma-d)W^2 by mean-zero Poincare. At dstar=1/2,1 compute exact weight certificates and take min with gamma-dstar. For a variable reserve d, alpha=min(1,d/dstar) gives
Q_d/W^2 <= (1-alpha)gamma+alpha gamma_dstar -(d-alpha*dstar).
This follows by linearity in diffusion and Poincare for the unused reserve. Take the minimum over both anchors and the Poincare bound. No viscosity is subtracted twice.

## Exact spatial verification

Numerically propose psi by truncated Poisson preconditioning of the sampled largest eigenvalue of A, with optional residual flattening. The proposal is not evidence. Quantize the even real coefficients of degree <=3 to integers over Q=2^40. Construct beta by exact rational Fourier convolution:
beta_hat(k)=-|k|^2 psi_hat(k)-sum_{p+q=k}(p.q)psi_hat(p)psi_hat(q).
Retain the full doubled support. Reconstruct beta at the spatial grid with the earlier checked rational integer DFT and bound coefficient/transform rounding by the earlier exact per-entry bound with L=sum |beta_hat|. Spatial interpolation contributes at most (2pi/N)^2/8 sum |k|^2 |beta_hat|, with pi<=22/7. Multiply beta by the exact rational diffusion weight; add it to the diagonal of the full 12x12 signed matrix. The GLOBAL-06 exact PSD factor or exact Gershgorin verification, plus the continuum error bounds for A and beta, gives a uniform bound. Numerical eigenvalues cannot accept a matrix alone. Preserve every weight and null coefficient for replay.

Independent controls include the exact scalar V=16 cos x, psi=2 cos x, d=1. Then beta=-2 cos x+4 sin^2 x and V+beta<=14 by (1-cos x)(10-4 cos x)>=0; the naive supremum minus Poincare gives 15. Verify the exact beta Fourier coefficients and sampled enclosure. Also retain zero, analytic shear, small data, exact matrix contraction and rejected insufficient PSD shift controls.

## Time-dependent nonlinear closure

Within an interval use the full GLOBAL-04 nonlinear spectral split. With cap q and positive reserve s=1-Bq, choose d=s if low split is zero; otherwise Young consumes s/2 and leaves d=s/2 with extra=A^2 q^2/(4d). The remaining d is exactly what enters Q_d above. No second Poincare deduction after combining the matrix and diffusion. Use the anchor gamma_d, add a valid signed triangle majorant for the difference of reference coefficients, and integrate the higher time polynomial terms. Independently minimize against the previous GLOBAL-06 matrix rate minus d.

If W' <= (a + sum_j b_j theta^j)W+F_R with b_j>=0, let h be interval length, m>=int F_R, B=h sum_j b_j/(j+1). Uniform peak exponent is p=h max(a,0)+B, endpoint exponent e=h a+B. By variation of constants peak <=(x+m)exp(p), endpoint <=x exp(e)+m exp(p). For e<0 use exp(e)<=(1-e/16)^(-16); for nonnegative exponents use the existing rational upper exponential. Strict peak<q closes the interval. Every accepted interval retains a positive reserve before applying the combined form. Store residuals, weight, cap, split and proof rows.

## Scope and campaign

Test unchanged original K=10/K=12, finer time and spatial grids, lambda variations, reversed phase, shear and small controls. Compare against the previous matrix rate on the same cap and interval; log extra savings beyond Poincare and the last validated horizon. Reach the decaying region and small H1 tail if possible. Arithmetic checks and a successful CI job are not a proof for arbitrary data. An original-data global claim requires the small-H1 tail or another verified infinite-time continuation. Independent mathematical/code review and registered NHC integration are still required.
