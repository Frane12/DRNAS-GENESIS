# NS-GLOBAL-SYSTEM-08 — invariant dissipative regions and two-norm bridge

Scope: unchanged unforced mean-zero incompressible Navier–Stokes on normalized 2pi-periodic T^3, viscosity 1. This is not the universal periodic or R3 regularity problem. Previous horizons were limited by accumulated error overestimation, not a detected singularity.

## Three analytic invariant gates

For a smooth mean-zero solenoidal field u, write X=||grad u||_2, Y=||Delta u||_2. The exact Fourier bound ||u||inf<=B0 Y gives X X' +(1-B0 X)Y^2<=0. Thus X<1/B0 is a forward invariant dissipative region and supplies H1 continuation. B0 is the rigorous outward Fourier sum bound from GLOBAL-04.

A less restrictive critical Fourier gate is A_-1(u)=sum_{k!=0}|u_hat(k)|/|k|<1. From the divergence-free Fourier equation and norm regularization,
A_-1' + A_1 <= A_0^2 <= A_-1 A_1.
The ball A_-1<1 is invariant, and integral A_1 is finite on every maximal smooth interval; ||grad u||inf<=A_1 gives continuation by the standard Sobolev energy estimate. This works for arbitrary frequencies, not just a truncated system. At a certified endpoint u=U+v, bound A_-1(U) from its exact coefficients, and A_-1(v)<=A_M ||v||_2+B_M||grad v||_2 by low/high Cauchy-Schwarz, with the complete Fourier tails from GLOBAL-04 at lambda=0. This can admit high-H1 initial data.

A third gate is a neighborhood of any exact single Fourier sine pair V(t)=exp(-|k|^2 t)V(0). Its self-advection vanishes by solenoidality. For w=u-V, use the H1 error inequality of GLOBAL-03 with R=0 and G=2||S_V||op+||Hess V||F. Its time integral is <=2|b_k|(1+1/|k|)<=4|b_k| for the imaginary coefficient b_k. If ||grad w(0)||_2 exp(int G)<1/B0 then w remains small forever by the bootstrap; V decays and full u is globally regular. Use the exact conservative exponential bound exp(g)<=2^ceil(2g). At an endpoint choose one Fourier pair from U and bound the remaining H1 norm plus X_error. This is a sufficient open neighborhood even around large exact shear, not a statement about general large flows.

These are sufficient conditions, not necessary conditions. A numerical reference entering a region is insufficient: the full solution must be enclosed there, and every preceding interval must close. The analytic claims require independent review and are not newly registered NHC certificates.

## Two-norm continuation bridge

For v=u-U let L=||v||_2, X=||grad v||_2, Y=||Delta v||_2. Let s>=sup_x max(0,-lambda_min S_U), H>=sup_x||Hess U||F. The exact L2 energy identity cancels transport and the self term, giving L L'+X^2<=s L^2+F0 L, where F0=||R||2. Thus L'<= (s-1)L+F0 by Poincare. This bound does not require a small H1 error and can be used on any smooth interval. Use variation of constants, uniform s and exact mass of F0 to compute L_peak and L_end.

For X<q, use GLOBAL-04's unweighted low/high split and retain d>0, extra C>=0 after Young:
X X'+d Y^2 <= (2s+C)X^2+H L X+F1 X,
F1=||grad R||2. With L<=L_peak and X^2<=L Y (Fourier Cauchy-Schwarz),
X' <= a X+b-d X^3/L_peak^2+F1, a=2s+C, b=H L_peak.
This is a dissipative cubic scalar majorant, not the actual PDE evolution. For any r=k L_peak>=0 its concavity gives the globally valid tangent
a X+b-d X^3/L_peak^2 <= -(3d k^2-a)X + b+2d k^3 L_peak.
The identity X^3-3r^2 X+2r^3=(X-r)^2(X+2r)>=0 proves it. When c=3d k^2-a>0, solve the constant affine comparison with equilibrium B/c, B=b+2d k^3 L_peak. If x>=B/c, exp(-c h)<=1/(1+c h) gives endpoint upper bound. If x<B/c, 1-exp(-c h)<=min(1,ch) gives endpoint upper bound. The no-forcing trajectory is monotone, so peak<=max(x,endpoint_without_forcing)+m1, endpoint<=endpoint_without_forcing+m1, where m1 bounds integral F1. Also test the separate Poincare linear majorant. Choose any candidate whose strict peak<q; all candidates satisfy the same analytic hypotheses. The smallest accepted endpoint propagates. If none close, report UNKNOWN. Norm regularization justifies division at zero; if exact L_peak=0, the error is identically zero.

## Exact verification and controls

The checked integer C++ convolution of GLOBAL-06 now outputs both L2 and H1 residual squared bounds for every time-polynomial coefficient, with all generated wavevectors. Fixed-point roots and signed spatial strain enclosure from GLOBAL-05 bound the complete continuum; time monomials use uniform outward sums. Every accepted step uses rational arithmetic, positive dissipation, exact reference continuity and exact initial data. Retain proposal coefficients for replay. Compare the two-norm proof horizon with prior campaigns, but never replace the earlier bound by a weaker one as a conclusion. Test exact residual against independent rational initial RHS, invalid divergence, cubic tangent identity, large shear and near-shear tail, critical high-H1 sine, small-data tail, original and reversed cases.

No automatic global promotion: an original-case global claim requires one of the rigorous tail gates reached on a validated path, or another rigorous infinite-time proof. Even then the result is specific to this initial datum. Universal regularity remains UNKNOWN; independent review and NHC registration remain open.
