# DRNAS NS-SAT — COUPLED PRODUCTION & QUADRATIC BRAKE
24 December 2026. Full smooth unforced 3D NS, all Leray projections, nonzero solution up to any smooth endpoint. No global proof.

## 1. Factor audit and exact second jet
Current convention E=||u||²/2, Z=||omega||², H=P-D=Z'/2, E'=-nu Z, J' = H_+²/Z³. For Q=2EH/(nu Z²), phi=H_+/(2 Z²), gamma=nu Z/E, k=2E/(nu Z²), the corrected identities are:
    Q' = k H' - gamma Q(2Q+1),
    phi' + 2 J' = 1_{H>0} H'/(2 Z²)  (a.e.),
    gamma' = gamma²(Q+1),
    k'/k = -gamma(2Q+1),
    Q'' = k H'' - gamma(6Q+2)Q' - gamma² Q(2Q+1)(3Q+2).
The last identity follows by differentiating Q', then substituting kH'=Q'+gamma Q(2Q+1). Hence at H>0, Q'>0, Q''>=0, the exact necessary curvature threshold is
    k H'' >= gamma(6Q+2) Q' + gamma² Q(2Q+1)(3Q+2).
These are the actual quadratic/cubic brakes; the factors cannot be taken from a different enstrophy convention.

Set A=-Delta, w=u_t, z=w_t, y=w_tt. Let LER denote the full Leray projector. Derivatives of full NS are
    w = LER(u×omega)-nu A u,
    z = -nu A w - LER[(u·grad)w+(w·grad)u],
    y = -nu A z - LER[(u·grad)z+(z·grad)u+2(w·grad)w].
No independently selected pressure or strain is allowed. In pressure form,
    -Delta p_t = 2 sum_ij (partial_i u_j)(partial_j w_i),
    -Delta p_tt = 2 sum_ij [(partial_i w_j)(partial_j w_i)+(partial_i u_j)(partial_j z_i)].
Pressure-gradient direct inner products against divergence-free a=A u vanish globally, but pressure is retained through w,z,y, not deleted from the dynamics. Exactly
    H=<a,w>,
    H'=||grad w||²+<a,z>,
    H''=3<grad w,grad z>+<a,y>.
The Fourier code must include the complete support of w,z,y, including nonlinear modes outside the initial support. Equivalent derivative checks based on P,D may use b=LER(u×omega), b_t, b_tt:
    P'= <Aw,b>+<a,b_t>, D'=2nu<a,Aw>,
    P''=<Az,b>+2<Aw,b_t>+<a,b_tt>,
    D''=2nu(||Aw||²+<a,Az>).
Do not conflate Taylor jet, a finite actual trajectory, and indefinite repetition.

## 2. A clock distinction
Let sigma(t)=log(E(0)/E(t)), positive while E>0. Since sigma'=gamma:
    d log Z/dsigma=Q,
    d log m/dsigma=Q+1,  m=Z/(2E),
    dQ/dsigma=2E² H'/(nu² Z³)-Q(2Q+1),
    dJ/dsigma=(nu/(4E)) Q_+².
These are exact for the same flow. Physical-time Q'' is not energy-clock curvature. Bounded Q alone would not ensure bounded J if E becomes small or if sigma diverges; no positive lower energy is assumed at an unknown endpoint. A proposed proof using only the normalized quadratic drag must account for the numerator H' and the changing energy weight.

## 3. An actual nonnegative algebraic companion to phi
Write b=LER(u×omega), B_L=||b||², d=c-b/(2nu), L=nu||d||², c=A u-mu. By the completed square:
    H=B_L/(4nu)-nu Z²/(2E)-L.
Define F=B_L/(8nu Z²), Psi=F-phi. On H>0:
    Psi=L/(2Z²)+nu/(4E) >= 0.
On H<=0, Psi=F>=0. This gives an explicit nonnegative companion from the existing *actual* coupled fields, not an arbitrary time integral. It is continuous across H=0. Its evolution is exact:
    F' = B_L'/(8nu Z²) - (4H/Z) F.
Consequently on H>0, F'+2J' <= B_L'/(8nu Z²), because F>=phi. On H<0 the normalization can recharge F, so that inequality cannot be used there.

A record-normalized version eliminates fictitious refill: for M=max_{s<=t} Z(s), rho=log(M/M0), F_M=B_L/(8nu M²), phi_M=H_+/(2M²), Psi_M=F_M-phi_M>=0. The record action j_rec=M'^2/(4M³) satisfies
    F_M' + 2 j_rec <= B_L'/(8nu M²).
Off advancing records rho'=0 and j_rec=0; on advancing records M=Z, rho'=2H/Z so 2rho' F_M>=2j_rec. This pays the quadratic action once, directly from the actual record normalization, not from spare viscosity. Exact, but not a full closure.

## 4. Full signed physical source for this particular companion
Introduce C_mix=LER sum_j partial_j u×partial_j omega; differentiate full Lamb field using w=b-nu A u and product rule:
    b_t = nu Delta b - LER[(u·grad)b+(b·grad)u] - 2nu C_mix.
Therefore
    B_L' = -2nu||grad b||² - 2<b,Sb> -4nu<b,C_mix>.
The mixed term is exactly a gradient/geometry pairing:
    <b,C_mix> = -integral b·sum_j (partial_j u·grad)partial_j u
               = integral S_b : (grad u (grad u)^T).
Here S_b is the symmetrized spatial Jacobian of b, and the isotropic part of the last tensor vanishes on pairing with S_b by div b=0. All pressure is included through the true nonlocal Leray b. No separate absolute-value estimates are used in this identity. Combining with the previous inequality:
    F_M' + 2 j_rec + ||grad b||²/(4 M²)
         <= [-<b,Sb>/(4nu) - integral S_b : (grad u (grad u)^T)/2]/M².
This is one alternative signed ledger; do not aggregate its dissipation with the previously paid v-ledger to claim extra reserve. It concretely realizes the requested storage construction and isolates the combined strain/mixed-viscous transfer. It does NOT prove that the right side is bounded by C Z, nor that it cancels cumulatively on an unrestricted solution. Merely declaring the RHS small would be a new unproved assumption. We have no such claim.

By FINAL-CLAIM-AUDIT.md, on a hypothetical finite strong singular lifetime the signed integral of the right-hand side divided by rho(t)² must tend to +infinity (since F_M>=0 and 2j_rec sits on the left). Even a quadratic-log upper bound would suffice; the present identity makes its physical content explicit. No need to bound the absolute value of each term or prove individual saturation.

## 5. Status
Exact derivative and companion construction established. Numerical/exact SAT results and full-trajectory comparisons archived separately. No proof of the unrestricted cumulative signed source; no claim that Q',Q'' cannot both be positive. The task is to determine if the actual jointly signed deformation/geometry source can sustain the necessary superquadratic growing record debt through arbitrary refills. The finite-energy budget is already used once in the continuation step.
