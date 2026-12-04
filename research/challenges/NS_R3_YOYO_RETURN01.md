# NS R3 YOYO-RETURN01 — noncommuting cycle memory and viscous transfer

Stacked research draft on FEEDING-OBSTRUCTION03 #212, pinned parent 9e360afe4aac6212342d37d19143707960650f3e; related #208, #211, #213 and #153. Scope: unforced incompressible NS on R3 with fixed nu>0 and smooth divergence-free finite-energy H^s initial data, s>=5. All estimates before any putative maximal smooth time T*. This is a conditional continuation lemma and exact kinematic obstruction, not global regularity, trajectory simulation, or native SAT.

## 1. Four-phase obstruction to scalar return

Let A=log(r) diag(1,-1,0) and B=log(r) [[0,1,0],[1,0,0],[0,0,0]], r>=1. Both are symmetric trace-free. Four unit-duration phases A,B,-A,-B have exactly zero integrated gradient. Their ordered matrix product is C=e^A e^B e^-A e^-B, with e^A=diag(r,1/r,1) and e^B the 2x2 block with diagonal (r+1/r)/2 and off-diagonal (r-1/r)/2, plus third diagonal 1. For the upper 2x2 block, det C=1 and tr C=2-(r-1/r)^4/4. At r=3, the block is [[-119/9,160/9],[-160/81,209/81]], tr=-862/81<-2, so the two real eigenvalues are reciprocal, negative, and one has modulus >1. Iteration along its eigenvector amplifies exponentially. In contrast A,-A,B,-B gives the identity exactly. Thus even a zero integrated full strain matrix does not imply return. These are imposed kinematic gradients, not gradients of a demonstrated finite-energy NS trajectory. No PDE counterexample is claimed.

## 2. Exact viscous, time-ordered transfer

Write omega=curl u, A(t,x)=grad u with A_ij=partial_j u_i. The vorticity PDE is
    partial_t omega+u.grad omega=nu Delta omega+A omega.
For 0<=s<=t<T* and fixed x, let X_l solve the reverse-time diffusion
    dX_l=-u(t-l,X_l) dl+sqrt(2 nu) dW_l, X_0=x, 0<=l<=t-s.
Along it let A_l=A(t-l,X_l), and M'_l=M_l A_l, M_0=I. These coefficients are bounded on each compact smooth prefix by the H^s assumptions. Ito's product rule cancels the stretching and leaves a martingale:
    d[M_l omega(t-l,X_l)] = sqrt(2 nu) M_l grad omega(t-l,X_l) dW_l.
The stochastic integral has zero expectation (bounded coefficients and finite prefix; equivalently localization then dominated convergence). Hence
    omega(t,x)=E[M_(t-s) omega(s,X_(t-s))].
This is time-ordered; replacing M by exp(integral A) without a commutation condition is invalid.

Define K(s,t)=sup_x E ||M_(t-s)||op. Then
    ||omega(t)||inf <= K(s,t)||omega(s)||inf.
One can also use sup_(x,|v|=1) E |M^T v|, by duality, which is no larger. Since trace A_l=0, det M_l=1 and the operator-norm bound K>=1. Thus the norm-only transfer cannot prove a strict uniform contraction of arbitrary vectors; direction-field correlation or stochastic cancellation in the actual expectation would be needed for that stronger claim. The actual Navier-Stokes pressure acts through u and A, not as a separate term in the curl equation. Viscosity is retained in the diffusion, not replaced by a phenomenological damping term.

## 3. Explicit sufficient bound via cycle commutators

For each path let L_l=int_0^l A_h dh. Set N=M exp(-L). Differentiating M=N exp(L) gives N'=N C where
    C=e^L A_l e^-L - (d exp(L)/dl) e^-L
     =int_0^1 theta e^(theta L) [L,A_l] e^(-theta L) dtheta.
The matrix-exponential derivative identity follows from its absolutely convergent series, or the standard integral derivative formula. It gives
    ||C|| <= (1/2) exp(2||L||) ||[L,A_l]||.
Also ||exp(L)||op <= exp(lambda_max(sym L)), by the differential inequality for exp(h L)v, 0<=h<=1. Thus pathwise
    ||M_d||op <= exp(lambda_max(sym L_d)
        + (1/2) int_0^d exp(2||L_l||op) ||[L_l,A_l]||op dl).
This gives a sufficient computable-in-principle target for K by taking expectation and sup_x of the right-hand side. It separates accumulated return (endpoint L) from the noncommuting defect. It does NOT imply a bound uniform in time or data. The crude exp(2||L||) factor may be large. For exactly commuting gradients the commutator term vanishes; if L_d=0, M_d=I. For the zero-sum four-phase fixture in section 1 the commutator term cannot simply be dropped.

## 4. Cycle lifetime continuation criterion

Take any partition 0=t_0<t_1<... increasing to finite T*; all endpoints lie before T*. Put K_j=K(t_j,t_(j+1)), G_j=sup_(t_j<=t<=t_(j+1)) K(t_j,t), Delta_j=t_(j+1)-t_j, Omega0=||omega(0)||inf. From the representation, iteration gives
    ||omega(t)||inf <= Omega0 G_j prod_(i<j) K_i for t in cycle j.
If sum_j Delta_j G_j prod_(i<j) K_i < infinity, then integral_0^T* ||omega||inf dt < infinity. The global enstrophy identity for Y=||omega||2^2 is
    Y'/2+nu||grad omega||2^2=int omega.S omega
    <= ||omega||inf ||S||2 ||omega||2 <= ||omega||inf Y.
Gronwall uniformly bounds Y up to T*, and the standard H1 local existence/continuation theorem for incompressible NS on R3 then extends beyond T* (energy is bounded too). Hence the proposed finite maximal smooth time is impossible under the summability assumption. A slightly sharper condition replaces Delta_j G_j by int_cycle K(t_j,t) dt. No uniform bound on the product alone is necessary.

For example, if K_j<=k, G_j<=g and Delta_j<=d q^j, 0<q<1, the integral is bounded by Omega0*g*d/(1-k*q) when k*q<1. The illustrative k=3/2, g=2, d=1/2, q=1/2 gives 4 Omega0. Equality k*q=1 or greater does not imply blowup; the sufficient series bound is then inconclusive. The constants are hypothetical bounds, not measurements of NS.

## 5. Arithmetic replay and next obligation

Local exact Python Fraction replay: 42 matrix fixtures (determinant, commutator trace, reordered cancellation) and 64 budget fixtures across subcritical/equality/supercritical ratios; all passed. Source SHA256 5005fa84711cb0c1e67073f1163a548687e82405a07b7ee72d2e86b299e21793. No stochastic trajectories or enclosures of actual K_j or G_j are computed. No native decision or global proof, independent analytic review pending.

Next actual research obligation: use existing certified continuum time slabs and residual bounds to estimate the full time-ordered transfer or actual direction-conditioned expectation, including all spatial paths and tail errors, not only one sampled vortex center. Seek a scale-to-scale return/cancellation estimate for the same solution, with summable cycle budget. Neither global energy dissipation alone nor scalar strain-sign cancellation supplies it. Do not assume commuting gradients or extrapolate periodic proxies to R3. This stacked draft is inactive: no scheduler/registry/main edits, no standalone research workflow, no automatic merge. Existing native-gated orchestrator and reviewed integration are required for an official research campaign.

Status: arithmetic PASS; analytic_review PENDING; trajectory NOT_COMPUTED; native_new_decision NOT_RUN; universal_regularity UNKNOWN.
