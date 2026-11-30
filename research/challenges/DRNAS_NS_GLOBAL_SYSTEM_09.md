# NS-GLOBAL-SYSTEM-09 — weighted matrix-cubic hybrid and invariant continuation

Unchanged unforced mean-zero incompressible 3D Navier–Stokes, viscosity 1, normalized periodic torus. GLOBAL-08 reached 317/1024 for the original stress datum but did not reach an invariant tail. This campaign combines GLOBAL-06's signed 12x12 matrix energy bound with GLOBAL-08's two-norm cubic mechanism.

## Weighted interpolation and nonlinear reserve

Let v=u-U, L=||v||2, X=||grad v||2, Y=||Delta v||2, W^2=X^2+lambda L^2, V^2=Y^2+lambda X^2. Fourier Cauchy-Schwarz gives X^4<=L^2 Y^2. For L>0,
V^2 >= W^2(W^2/L^2-lambda).
Indeed the difference is Y^2-X^4/L^2. Also V^2>=W^2 by mean-zero Poincare. Replacing L by any independently proved upper bound ell preserves the inequality. With L=0 the error vanishes.

The weighted linear energy form is bounded by gamma W^2 via GLOBAL-06's whole-space signed matrix enclosure. For any cutoff M, bound the low Fourier sum of |v_hat| by the lesser of A W and sqrt(n_M) L, where A^2=sum_{0<|k|inf<=M} 1/(|k|^2+lambda) and n_M=(2M+1)^3-1. Bound the high sum by B V with B^2=sum_{|k|inf>M} 1/(|k|^2(|k|^2+lambda)). On a cap W<q the nonlinear self term is at most low W V+B q V^2. Here low^2<=min(A^2 q^2,n_M ell^2). For reserve s=1-B q>0 choose 0<d<s, using Young to obtain C=low^2/(4(s-d)); for M=0 set d=s and C=0. The resulting inequality is
W W'+d V^2 <= (gamma+C) W^2+F_W W,
where F_W^2=||grad R||2^2+lambda||R||2^2. No dissipation is counted twice.
Consequently each of the following scalar upper bounds is valid:
W' <= (gamma+C-d) W+F_W,
W' <= (gamma+C+d lambda) W - d W^3/ell^2+F_W.

The unweighted path separately uses X' <=(2s_U+C)X+||Hess U||F ell -d X^3/ell^2+F_1 or its Poincare alternative, with its own cap and d. Here s_U bounds the negative eigenvalue of the reference strain. L2 uses L' <=(s_U-1)L+F_0, valid without a small-H1 hypothesis.

All scalar comparisons use the exact affine tangent construction from GLOBAL-08. For r=k ell, a X+b-d X^3/ell^2 <= -(3d k^2-a)X + b+2d k^3 ell because (X-r)^2(X+2r)>=0. Positive damping comparisons yield rational peak and endpoint bounds. The code tries a finite set of q,M,d,k and accepts only strict peak<q. A failure is UNKNOWN, not singularity. Larger spectral split options use exact cube-shell count and integral tail bounds, A_M^2<=A_16^2+26(M-16) and B_M^2<=24/M+2/(3M^3) for M>16. All choices preserve full Fourier support.

## Independent routes and norm reconciliation

At the beginning of each interval retain certified upper bounds l,x,w for the same error. Obtain ell and L_end from L2 first. Compute independent unweighted and weighted tube candidates. Either successful tube bounds H1 and closes the interval by the standard H1 continuation criterion. Only bounds from successfully closed tubes may propagate. At a common endpoint use X<=W, L<=X, L<=W/sqrt(lambda), W<=sqrt(X_bound^2+lambda L_bound^2), with outward rational square roots. This permits the two methods to help each other without circular use of an unsuccessful proof. The actual Navier–Stokes equation is not modified.

Every step audits the full rational polynomial residual, all generated wavevectors through twice the reference cube. The C++ integer convolution emits three squared coefficient norm bounds, for weighted H1, L2, and unweighted H1, and verifies the exact weighted sum relation. The accepted matrix upper bounds use the inherited signed integer PSD/grid enclosure, with explicit continuum spatial error and uniform time perturbation bounds. FFT and floating eigenfactor generation are only candidate sources. All rational coefficients and proof rows are retained. Test exact residuals, rejection of non-solenoidal inputs, weighted spectral moment identity, scalar cap closure, and the inherited matrix and invariant-region controls.

The three GLOBAL-08 tail gates are checked on the full enclosed physical field, not just the reference. A positive result would apply only to the supplied initial datum. This is not independent peer review or a new registered NHC certificate. Universal periodic and R3 regularity remain UNKNOWN.
