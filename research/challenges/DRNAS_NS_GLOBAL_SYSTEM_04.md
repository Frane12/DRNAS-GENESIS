# NS-GLOBAL-SYSTEM-04 — adaptive whole-system dissipative proof tube

Scope: unchanged 3D incompressible unforced NS on the volume-normalized 2pi-periodic torus, viscosity 1. Follow-up to GLOBAL-03 (original datum reached t=11/256). The goal is to remove unnecessary loss in the error estimate and test whether the original trajectory can be validated through its observed enstrophy peak, not to claim a universal result.

Let v=u-U, X=||grad v||_2, Y=||Delta v||_2, L=||v||_2. For a fixed nonnegative weight lambda define W^2=X^2+lambda L^2 and V^2=Y^2+lambda X^2. For real mean-zero solenoidal fields Poincare implies V^2>=W^2. The residual is R=U_t+P(U.grad U)-Delta U. Pair with -Delta v+lambda v.

The two linear H1 terms containing first derivatives of U are contractions of symmetric strain S_U with rows or columns of grad v (antisymmetric parts cancel), each bounded above by ||S_U||op X^2. The Hessian term is at most ||Hess U||F X L. The linear L2 term is at most lambda ||S_U||op L^2; the transport terms and self-advection in L2 cancel. For lambda>0, XL<=W^2/(2 sqrt(lambda)); for lambda=0 use L<=X. Thus the linear bound is G_lambda W^2 with
G_lambda=2||S_U||op + c_lambda||Hess U||F,
c_0=1, c_lambda=1/(2sqrt(lambda)) for positive lambda. For a solenoidal Fourier coefficient a_k, the symmetric gradient mode is a scalar times sym(k tensor a_k), with operator norm |k||a_k|/2. The reference is real with imaginary sine coefficients, so summation of those norms bounds S_U globally. Full Hessian Frobenius norm is bounded by sum |k|^2 |a_k|. Integrate the monomial bounds in time with outward rational arithmetic.

For arbitrary integer cutoff M, split the Fourier sum for ||v||infty:
||v||infty <= A W + B V,
A^2=sum_{0<|k|inf<=M} 1/(|k|^2+lambda),
B^2=sum_{|k|inf>M} 1/(|k|^2(|k|^2+lambda)).
The tail beyond cube 16 is bounded by 24/16+2/(3*16^3), using the exact shell count and integral comparison. The weighted residual norm is F_R=(||grad R||^2+lambda||R||^2)^(1/2). The self term is <=||v||infty X Y<= A W^2 V+B W V^2. Hence on a cap W<q with s=1-Bq>0,
W W' + s V^2 <= G_lambda W^2+A W^2 V+F_R W.
For M>0 use Young with d=s/2 to keep d V^2 and add A^2 q^2/(4d) W^2. For M=0 choose d=s and zero extra rate. This yields, after norm regularization at zero,
W' <= (G_lambda+extra-d)W+F_R.
Given interval h, g>=integral G_lambda and m>=integral F_R, sufficient peak and endpoint bounds are
peak=(x+m)exp(g+extra*h),
end=(x exp(-d*h)+m)exp(g+extra*h).
Strict peak<q closes the interval by continuity; endpoint propagates, not the peak. The factor exp(z) is upper bounded by (1-z/16)^(-16) for 0<=z<1; exp(-dh)<=1/(1+dh). All bounds are rounded outward and every accepted step has positive reserve d. Caps and cutoffs may change, but lambda stays fixed across the entire trajectory, so no norm conversion is hidden.

The C++ residual helper from GLOBAL-03 retains all generated modes, modifies its exact squared-norm weight from |k|^2 to |k|^2+lambda and accepts reference cubes up to 8. No physical mode is deleted from the proof. Coefficient continuity, mean zero, odd reality and exact divergence constraints are checked. The integer envelope bounds all intermediate products; fixed 320-bit accumulation checks carries. Floating-point FFT is solely a candidate generator. Check exact constant shear, exact rational initial RHS and rejection of a forged nonsolenoidal input. Preserve coefficients and rerun the full audit with --replay; this is arithmetic replay, not independent mathematical review or a new NHC certificate.

If a validated endpoint satisfies ||grad U||_2+W<1/5, the existing unweighted small-H1 tail argument supplies global regularity for that specific datum. Finite cap failure is UNKNOWN, not a singularity. The universal R3 and periodic problems remain open.
