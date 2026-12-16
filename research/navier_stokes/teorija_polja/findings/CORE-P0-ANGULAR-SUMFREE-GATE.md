# P0 — exact angular sum-free gate for high-band cubic production
2026-12-16. Analytic continuation of 979bbf6636b6ba22d0d3d788d59de1da3c9b697f and 20a2d2e957a63e3e170fb1e4240473da946f9f4d. Motivated by the forced singularity construction, not an audit of its complete proof or a claim of bibliographic novelty. Smooth unforced finite-energy R3 solution prefix, nu>0. All norms are physical-space integrals.

## Exact selection rule
Fix a spatial axis. Let T_theta u(x)=R_theta u(R_{-theta}x) (with translated coordinates if necessary), the unitary rotation action on solenoidal vector fields. Angular projections Pi_m are the character projections of this action; real fields have conjugate paired m,-m. The Laplacian, Leray projection and spherical spatial-frequency projections commute with T_theta. The bilinear operator B(u,v)=(u.grad)v is equivariant, hence B(Pi_i u,Pi_j v) lies in angular mode i+j, including the cylindrical basis rotation. No scalar-component shortcut.

For integer M>=1 let A_M={m: M<=|m|<2M}. If i,j in A_M have the same sign, |i+j|>=2M; opposite signs imply |i+j|<=M-1. Thus (A_M+A_M) intersect A_M is empty. If a=P_{A_M}u, then P_{A_M}B(a,a)=0 exactly, and <Delta a,B(a,a)>=0 since Delta preserves angular support. For u=a+b, the projected evolution of a has only B(a,b), B(b,a), B(b,b), plus viscosity and pressure/Leray. This is a fixed-axis, fixed-M statement; do not differentiate time-dependent projections. It does NOT imply damping of a under arbitrary coupling.

## Full P0 high-band cubic production gate
At a fixed spatial Fourier cut K, let w=P_{>=2K}u, a=P_{A_M}w, b=w-a. Write S_j=sym grad j, Y_j=||grad j||2², X_j=||Delta j||2². Rotational projections are orthogonal in these norms; Y_w=Y_a+Y_b, X_w=X_a+X_b. P0 high-only source H(w)=2<Delta w,B(w,w)>=-(8/3) int tr S_w^3 by Betchov. Since H(a)=0, expanding the cube under the trace gives
H(w)=-(8/3) int [3 tr(S_a² S_b)+3 tr(S_a S_b²)+tr(S_b³)].
Pointwise, absolute value of the bracket <= (9/2)|S_b|_F (|S_a|_F²+|S_b|_F²) by Cauchy and 3ab<=1.5(a²+b²). Hence |H(w)|<=12||S_b||2 (||S_a||4²+||S_b||4²). For homogeneous Sobolev constant C_S on R3, interpolation gives ||S_j||4²<=C_S^(3/2)||S_j||2^(1/2)||grad S_j||2^(3/2)=(C_S^(3/2)/2)Y_j^(1/4)X_j^(3/4). Use Holder on the two summands. Therefore
  |H(w)| <= C_ang Y_b^(1/2) Y_w^(1/4) X_w^(3/4)
          = C_ang eta^(1/2) Y_w^(3/4) X_w^(3/4),
  C_ang=3 sqrt(2) C_S^(3/2), eta=Y_b/Y_w (zero if Y_w=0).
Units: eta dimensionless, H L³/T³. This is an exact continuum estimate. It needs no assumption of narrow radial bandwidth, axisymmetry, or external forcing; small eta is a separate dynamical question.

Set f=X_w/X, with zero for empty denominators. Maximize a x^(3/4)-2nu x on x>=0: maximum 27 a^4/(2048 nu³). Then
  (H-2nu X)_+ <= [27 C_ang^4/(2048 nu³)] eta² f³ Y_w³.
Using the centered radial variance sigma=V/X_w from 979bbf6, combine the two bounds as
  (H-2nu X)_+ <= C nu^(-3) f³ Y_w³ min(eta²,sigma³),
where C=max(27 C_ang^4/2048,27 C_H^4/2048). No independence assumed; this is a minimum, NOT a product.

## P0 continuation criterion, conditional
Retain K_n=K0 (Y_n/Y0)^(1/3)(n+1)^(2/3), Y_n=2^n Y0, final ascent J_n with Y_n<=Y<=2Y_n, dD=nu Y dt. From 20a2d2e, finite first H1 blowup requires sum_n (n+1)^(-1) int_J (H-2nu X)_+/Y dt = infinity. Since
  int_J (H-2nu X)_+/Y dt
   <= 2 C nu^(-4) Y_n int_J (Y_w/Y)^3 f³ min(eta²,sigma³) dD,
finiteness of the corresponding weighted sum suffices for continuation. Axis and integer M may be chosen separately on each block without differentiating angular projections. It is not proved that arbitrary high-band fluid concentrates in a sum-free angular shell; pure axisymmetric data have eta=1 for all M when w nonzero, and broader angular spectra can have resonant triads. No claim global regularity follows. The useful change is a structural gate on cubic production complementary to radial variance, on the same P0 rather than a replacement theorem.

## Execution evidence
Previous GitHub Actions run 49815176375, job 153482414775, completed success; logs report all eight expected outcomes (six affine implications proved, two refuted). That run was an energy/exponent scope audit, not this angular lemma, not full OpenAI proof verification.
Local independent Python integer check: for M=1..256, 22,500,864 ordered pairs, all i+j outside A_M. 100 seeded random symmetric tracefree matrix Fourier polynomials with conjugate (real) coefficients in a sum-free angular shell: all cubic zero-mode coefficients zero exactly. Negative control with modes +/-1,+/-2 and each coefficient diag(1,1,-2) gives cubic zero-mode -36. These are combinatorial/tensor algebra checks, not a 3DNS simulation or a new native NEMESIS/NHC certificate.
Reproduce pair check:
```python
for M in range(1,257):
    A=set(range(M,2*M))|set(range(-2*M+1,-M+1))
    assert all(i+j not in A for i in A for j in A)
```
Next targeted DNS diagnostic on existing time-resolved record data: angular mode enstrophy distribution, eta_M(t), radial sigma(t), signed H and P0 weighted integral; include axisymmetric and broad angular controls, check spatial/angular quadrature convergence. Arbitrary axes and positive-time force withdrawal require actual data; not performed here. GLOBAL R3 OPEN.
