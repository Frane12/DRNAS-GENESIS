# DRNAS YO-YO — material affine deformation and nonaffine renewal 03
17 December 2026. Prewrite HEAD a7a78d1455fad1dc37011a900e7d0c53f78f52c5. Additive to ccadc15e and a7a78d14. No bibliographic novelty claim; exact smooth-prefix material moment identities, separated-field estimates, not a closed oscillator or a regularity proof.

## 1. Exact orthogonal splitting
Take a bounded open smooth material region V(t) of constant volume m>0 on a smooth finite-energy unforced incompressible R3 NS prefix. Set c=mean_V x, v=u-mean_V u, z=x-c; D_t z=v. Set M=int_V z tensor z (SPD since V has nonempty interior), N=int_V v tensor z, B=N M^-1, w=v-Bz, R=int_V w tensor w, C=int_V v tensor v. Then int w=0, int w tensor z=0, C=B M B^T+R. The relative kinetic energy K=tr C/2 splits exactly into K_aff=tr(B M B^T)/2 and K_res=tr R/2. B is a least-squares affine coefficient, not necessarily traceless even though div u=0. Its antisymmetric part is a fitted rotation, not automatically the mean curl. K_res is not identical to directional vorticity decoherence.

Let f=-grad p+nu Delta u and a=f-mean_V f=D_t v. Material transport gives M'=N+N^T=B M+M B^T and N'=int_V a tensor z+C. Differentiating N=B M and substituting C yields exactly
    B'+B²=(int_V f tensor z + R) M^-1.
Also M''=2 C+int_V(f tensor z+z tensor f). This is an exact forced matrix dynamics, not a closed harmonic oscillator. Pressure and viscosity plus residual covariance can affect the fit; no sign or frequency assigned.

## 2. Exact signed renewal between affine and nonaffine components
Write S_B=(B+B^T)/2 and W_aff,res=tr(S_B R). D_t w=a-B' z-Bv; multiplying by w, integrating and using orthogonality gives
    K_res'=-int_V w.grad p+nu int_V w.Delta u-W_aff,res.
Subtracting from K'=int_V v.f gives
    K_aff'=int_V (Bz).f+W_aff,res.
The exchange W_aff,res cancels identically in total K. No additional energy allowance and no universal sign. The residual is renewed by nonaffine forcing and the signed covariance/deformation coupling; even pressure cannot be identified with viscosity loss. The viscosity pairing here is not sign definite individually: if desired integrate by parts including boundary and B-dependent terms. For example algebraic B=diag(1,-1,0) and R aligned with either first or second axis gives opposite signs; this is a kinematic observation not a realized NS trajectory.

## 3. Affine acceleration cancels from residual pressure work, stronger spatial decay
For every constant vector g and matrix H, int w.(g+H z)=0 exactly. Taylor expand pressure gradient about c (segment may leave V but remains in the containing ball). With V subset B(c,r), define I4=int_V |z|^4. Then
    |J_p,res|=|int w.grad p| <= (1/2) sup_{B(c,r)} ||nabla³p||_mult sqrt(2 K_res I4).
In particular any exactly quadratic pressure does zero direct work on the residual, though B and its signed exchange can still change K_res. For p_far sourced by u tensor u outside B(c,R0), R0>r as in a7a78d14, fifth derivatives of Newton kernel 1/(4pi|x|) have terms with absolute coefficients 945 + 10*105 + 15*15=2220, hence
    sup ||nabla³p_far||_mult <= (1110/pi) E0/(R0-r)^6,
    |J_p,res,far| <= (555/pi) E0 sqrt(2 K_res I4)/(R0-r)^6.
Use the multilinear norm on unit vectors; source vectors contracted with two indices. Constants conservative, not sharp. Same laboratory finite-energy frame caveat as prior split. Direct remote nonaffine pressure work is suppressed by an extra inverse distance power compared with the tidal affine work bound; geometric moment changes too, and these are different quantities, not a numerical ratio. For a harmonic quadratic far pressure with Hessian H, affine pressure work is exactly -H:M'/2. The residual pressure work is zero. For general far pressure the Taylor remainder must remain. Near pressure and viscous boundary/volume work are not closed by this estimate.

Dimensions: B T^-1, M L^5, R L^5/T², K L^5/T², M'' and C L^5/T², W_aff,res L^5/T³, third pressure derivative L^-1/T². For fixed gap d>0, bounded region r and finite T, K_res<=K<=E0, I4<=m r^4; direct cumulative far residual pressure work finite. No uniform bound as gap shrinks. For any smooth interval with K_res>0, the exact log K_res ledger consists of these three signed rates; a return K_res(b)=K_res(a) requires their net integral zero, not a universal cost per cycle. If a positive uniform deficit of normalized signed rates could be established, it would imply decay, but this is the missing estimate.

## Operational
Actual HEAD and recent Actions checked; latest 49915322266 unchanged. No new archive, DNS, mesh or dt refinement, dispatch or numerical proof. New analytic result is the coupled affine matrix equation, orthogonal energy exchange and extra separated-distance decay for residual pressure work. Next single priority: use actual full-field material histories to evaluate B, R, S_B:R, pressure Taylor remainder and viscous term, including censored RECHARGE08 and decaying DECAY02. Compare with independent directional/amplitude coherence measures, do not assume that affine residual is vortex death. If no archived material fields can be accessed, identify missing diagnostic rather than claim measurement. Global R3 OPEN.
