# LONG BRAKE CAPTURE — analytic lifetime bound for the full invariant-plane class

24 December 2026. **Exact scope: mean-zero periodic 2.5D solutions, with velocity having all three components, whose Fourier support lies in a fixed rank-two plane/lattice. NOT arbitrary 3D Navier-Stokes or the full-space localized data.** The new rational three-mode high-Q witness belongs to this class: wavevectors (1,1,0),(2,0,1),(3,1,1) are all orthogonal to n=(1,-1,-2). Thus its true periodic dynamics has an independently evolving two-dimensional planar flow and a transported normal velocity component. A generic small 3D perturbation or compact localization destroys this invariant structure. Earlier numerical observations of this witness must be labelled accordingly.

## 1. Exact full unforced decomposition
In an orthonormal frame of the plane with unit normal n_hat, write u=v+theta n_hat, independent of the normal coordinate. Here v is planar, div v=0. The full pressure is independent of the normal coordinate, v solves the unforced incompressible planar NS equations, theta_tau (physical time t here) +v·grad theta=nu Delta theta. Crucially, theta feeds no planar term. Both fields are mean-zero and remain so. Let lambda>0 be the least nonzero squared frequency of the planar reciprocal lattice, using normalized spatial means. Planar scalar vorticity xi obeys
    xi_t+v·grad xi=nu Delta xi.
Define
    X=||xi||², Y=||grad xi||², L_xi=||Delta xi||², U=||grad Delta xi||².
The full enstrophy is Z=X+Z_theta, Z_theta=||grad theta||². Full H=H_v+H_theta, H_v=-nu Y; and
    H_theta=-integral grad theta·S_v grad theta -nu||Delta theta||².
The exact total production is P_theta, because planar vorticity has no stretching production. This calculation handles the pressure physically, not by zeroing pressure of a generic 3D field.

## 2. Explicit decaying planar strain bound
All constants below depend only on the fixed planar lattice (via standard 2D Ladyzhenskaya, Poincare, and fixed finite-dimensional tensor norm factors), not on the normal scalar or time. Mean-zero derivatives obey
    ||f||_4² <= C_L ||f||_2 ||grad f||_2.
Use X'+2nu Y=0, Y>=lambda X:
    X(t)<=X0 exp(-2nu lambda t), integral_0^infty X<=X0/(2nu lambda).
By differentiating the vorticity equation once,
    Y'/2+nu L_xi=-integral grad xi·(grad v)^T grad xi.
Since ||grad v||_2=||xi||_2, Holder and the 2D inequality give absolute source <= C sqrt(X Y L_xi). Young uses nu L_xi/2, leaving
    Y' +nu L_xi <= C1 X Y/nu,
    Y(t)<=A_Y exp(-nu lambda t), A_Y=Y0 exp(C1 X0/(2nu² lambda)).
This also yields integral_0^infty sqrt(Y)<=2 sqrt(A_Y)/(nu lambda).

Differentiate with Delta:
    L_xi'/2+nu U = -integral Delta xi [(Delta v)·grad xi+2 sum_j (partial_j v)·grad partial_j xi].
In 2D div-free, Delta v is the rotated gradient of xi (up to sign). Hence the first term is at most C sqrt(Y) L_xi by Holder/Ladyzhenskaya. The second is bounded by C sqrt(X L_xi U) using ||grad v||_2=sqrt(X), ||grad²xi||_2²=L_xi and ||grad³xi||_2²=U (Parseval). Young with nu U/2 implies
    L_xi'+nu U <= (C2 X/nu+C3 sqrt(Y)) L_xi,
    U>=lambda L_xi.
Thus
    L_xi(t)<=A_L exp(-nu lambda t),
    A_L=L_xi(0) exp(C2 X0/(2nu² lambda)+2 C3 sqrt(A_Y)/(nu lambda)).
All estimates hold from initial smoothness on any local lifespan. Planar enstrophy and these bounds give continuation of the planar solution; the linear transported-diffusive scalar with its smooth planar coefficients stays smooth on every finite interval by standard energy/Sobolev estimates. No assumed 3D global regularity enters.

Fourier Biot-Savart and absolute convergence:
    ||S_v||_infty <= sum_{k!=0}|xi_hat(k)|
                   <= C_lattice sqrt(L_xi),
    C_lattice=(sum_{k!=0} |k|^-4)^(1/2)<infty
because the lattice has rank two. Therefore
    ||S_v||_infty<= A_s exp(-nu lambda t/2), A_s=C_lattice sqrt(A_L).
This is a finite explicit bounding constant (the crude exponent may be enormous; not the predicted measured crossing time).

## 3. Lifetime action, including all possible recharge intervals
Define
    t_c=(2/(nu lambda)) log_+(2 A_s/(nu lambda)),
taking t_c=0 if A_s=0. For t>=t_c, the true planar strain is <=nu lambda/2. Then
    H_v<=-nu lambda X,
    H_theta<=(||S_v||_infty-nu lambda) Z_theta<=-nu lambda Z_theta/2,
    H<=-nu lambda Z/2.
So all enstrophy increases and all subsequent positive J increments are impossible after this analytic cutoff. No assumption of monotonicity before t_c. Arbitrarily many individual positive/negative intervals prior to t_c do not invalidate the next estimate.

For all times the total spectral mean m=Z/(2E) satisfies the exact m'=P/E-2nu V <=2||S_v||_infty m, since P=P_theta<=||S_v||_infty Z_theta<=||S_v||_infty Z. Therefore
    m<=m_bar=m0 exp(4 A_s/(nu lambda))
and E(t)>=E0 exp(-2nu m_bar t) from E'=-2nu m E. Poincare gives on [0,t_c]
    Z>=z_min=2lambda E0 exp(-2nu m_bar t_c)>0.
Finally H_+<=||S_v||_infty Z and on t>=t_c, H_+=0:
    J_plus(infty) <= integral_0^t_c ||S_v||_infty²/Z dt
                   <= A_s²/(nu lambda z_min).
This includes every refill in the invariant-plane class. It is an exact lifetime bound in terms of planar initial vorticity data, full energy and mean frequency, viscosity and fixed lattice. No extra dissipation account is consumed. Classical 2D regularity is not a new result; the explicit bound translates that actual decoupled dynamics to the DRNAS action/record problem. In particular it applies to the new high-Q rational triad despite its arbitrarily large instantaneous Q and positive first and second derivatives. It does not bound the lifetime of a generic 3D near-planar perturbation, and no claim is made for the R³ localized fields.

## 4. What to test
The analytic cause is simple: the true planar strain loses its independent enstrophy supply and its amplitude must ultimately decay. The passive normal component cannot re-charge it. First measured Q''<0 is not the analytic cessation of H growth; finite simulation should locate Q' and H sign reversals and any refill before the analytic cutoff. For the unrestricted mechanism of interest, a fully three-directional initial field can regenerate the planar supply by nonlinear back-reaction. Need rank-three field tests and the joint signed ledger, not extrapolation of this special family.
