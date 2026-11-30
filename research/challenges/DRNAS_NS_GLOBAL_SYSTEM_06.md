# NS-GLOBAL-SYSTEM-06 — coupled 12x12 signed feedback and dissipation

Unchanged unforced incompressible 3D Navier–Stokes on the normalized periodic torus, viscosity 1. Continue the exact original IRS-08 datum, not an altered physical model. GLOBAL-05 reached 143/1024 with its scalar signed majorant.

## Coupled linear quadratic form
For v=u-U, G_ij=partial_j v_i, L=sqrt(lambda)*v, z=(vec G,L) in R^12, W^2=integral |z|^2. Let S be the reference symmetric gradient, H_ijk=partial_j partial_k U_i. The integrated linear part of the error energy identity is exactly
integral [-sum G_ij S_jk G_ik -sum G_ij S_ik G_kj
          -sum H_ijk G_ij L_k/sqrt(lambda) -L^T S L].
The reference transport cancels under periodic integration; antisymmetric parts of the two gradient contractions vanish. The pressure term disappears in the solenoidal pairing. This is a signed real symmetric matrix A(x,t) on all 12 components. Its gradient block is the negative sum of two Kronecker strain actions, cross block -H/(2 sqrt(lambda)), velocity block -S.

The error is solenoidal, so tr G=0 pointwise. Also integral tr(G^2)=0, by integration by parts on the periodic torus. For any spatially constant tau,eta subtract tau (tr G)^2 + eta tr(G^2) from the matrix form without changing the integrated linear term. Use tau=16, eta selected from a fixed rational list by approximate candidate ranking. The full selected matrix is then certified; these are not extra physical terms. A whole-space upper bound gamma on its largest eigenvalue gives integral linear growth <=gamma W^2. This is a bound on the full linear energy form, not the spectrum of the infinite-dimensional PDE generator.

## Exact matrix certificate and continuum enclosure
Reuse GLOBAL-05 rational Machin/Taylor DFT roots. For sine reference, strain Fourier coefficients are real even; Hessian coefficients are imaginary odd. Reconstruct both with integer separable DFT, checked int64 envelopes. Each root component error <=1/R; complex root product error <=7/R. With M=2K+1 the per-entry rounding+DFT+grid error for coefficient absolute sum L is (7L+2M^3+4M^2+4M+2)/R+1/T, including input quantization and both real/imaginary rounding. Bounds on sums of strain operator norms and Hessian Frobenius norms bound every respective component l1 sum. Matrix operator error <=6 epsS+3 epsH/sqrt(lambda), by the two Kronecker strain actions and the 9x3 Hessian cross block.

At a grid chunk propose a uniform shift q/D from floating eigensolve (D=2 sqrt(lambda) T). Propose rounded integer Cholesky factor J/LQ for the slightly smaller shift, then compute exactly
Rmat=(q I - A_integer)*LQ^2 - D J J^T.
Only accept when the symmetric residual has nonnegative diagonal dominance, hence PSD. Integer envelopes are checked before multiplication and row sums. If the proposed shift/factor fails, use exact Gershgorin. Approximate eigensolves cannot by themselves accept a certificate. Verify direct contraction, known diagonal shifts and a deliberately insufficient shift, exact shear at x=0 and zero field.

Bound the pure second spatial derivatives of the whole matrix by 2 Js+Jh/(2 sqrt(lambda)), with Js=sum |k|^2 ||S_hat||op and Jh=sum |k|^2 ||H_hat||F. The constant null terms do not contribute. Trilinear interpolation on the torus gives additional matrix norm error <= (2pi/N)^2/8*(2 Js+Jh/(2 sqrt(lambda))). Thus every spatial point is enclosed. Anchor in time and bound the full coefficient difference and cubic terms by valid triangle majorants. Take the minimum with the GLOBAL-05 bound. On the same intervals log the reduction relative to GLOBAL-05.

## Nonlinear and dissipative closure
Retain GLOBAL-04's exact weighted residual including every Fourier output (up to twice the reference cube), adaptive cap and split, positive viscosity reserve d, and rational peak/endpoint propagation. Dissipation gives -d W in the resulting scalar inequality, with V^2>=W^2; do not subtract it twice from the matrix bound. K up to 12 is supported with the same checked integer l1 envelope. All accepted arithmetic is rational; numerical reference generation and eigenfactor proposals are untrusted. Store reference coefficients and proof rows for replay. Small H1 tail gate applies only to the specific input. Universal periodic and R3 regularity remain UNKNOWN, and the new procedure needs independent mathematical/code review and registered NHC integration.

## Test plan
Compare original K=10 at two weights and two grids, K=12 at two time steps, reversed datum, exact shear and small control. Primary target: extend the original validated interval beyond 143/1024 toward t=1/2. A failed cap indicates the current majorant cannot close, not singularity.
