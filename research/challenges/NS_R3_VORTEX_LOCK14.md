# NS R3 VORTEX-LOCK14 — critical pressure-work recharge and radial Hardy brake

Research-only successor to LOCK13 #246 exact head 9fe1eba7bc656320a0a1d16ede4238975d5c4b3b (arithmetic CI 47501643418 succeeded). Whole-space unforced incompressible NS, fixed nu>0, normalized decaying Poisson pressure, sufficiently smooth decaying solution prefix. No novelty or universal regularity claim. This module analyzes the full velocity u's L3 pressure work, not the filtered residual v's work with omitted cross terms. No change to active scheduler, registry, main or proof memory.

## 1. General exact pressure recharge identity

Write m=|u|, n=u/m where m>0, j=m u, and P=-int j.grad p=int p u.grad m. Then (1/3)(int m^3)'=P-nu D, D=int m(|grad u|^2+|grad m|^2). The map u -> |u|u is continuously differentiable including at zero (its derivative there is zero). The material derivative is
 (partial_t+u.grad)j=m(I+n n^T)(-grad p+nu Delta u).
The material derivative of grad p is grad p_t+(u.grad)grad p. Integrating the transport derivative using div u=0 gives
 P' = int m[|grad p|^2+(n.grad p)^2]
       -nu int m[(I+n n^T)Delta u].grad p
       -int j.grad p_t
       -int m u_i u_j partial_ij p.
Take all m-weighted terms as zero at u=0. The temporal pressure is the actual full normalized pressure derivative, -Delta p_t=partial_ij(u_{i,t}u_j+u_i u_{j,t}). No independent external source is assumed. The first term is NONNEGATIVE: pressure's direct action can recharge the pressure work. The other terms, including pressure Hessian and nonlocal temporal pressure, are signed. The identity requires sufficient regularity/decay to differentiate and integrate (e.g. smooth compact initial data with local strong solution). It does not imply a sign for P' in general.

## 2. A strict negative recharge theorem for an entire radial-swirl class

At an instant when u=f(r)(-x_2,x_1,0) with smooth radial f (possibly sign changing, no monotonicity needed), take r=|x|, c=x_3/r, g=f^2, J(r)=int_0^r z^4 g(z) dz. Assume compact support or sufficiently rapid decay and smoothness at the origin. Such a field is exactly solenoidal and axisymmetric. With rho=sqrt(x_1^2+x_2^2), pressure is axisymmetric, so P=0 at this state. Local NS uniqueness preserves axisymmetry and p_t is axisymmetric; the term int j.grad p_t vanishes. The viscous term also vanishes at this instant since Delta u is azimuthal. Direct differentiation, or the formula in section 1, yields
 P' = int |u| [|grad p|^2-rho f(r)^2 partial_rho p] dx.
The actual normalized pressure satisfies (as in LOCK05) p=p0(r)+p2(r)P2(c), p0'=(2/3)r g, p2=-(2/3)J/r^3, P2=(3c^2-1)/2. These follow from the regular decaying solution of the l=0 and l=2 radial pressure ODEs; no Fourier truncation.
Set A=r g, B=J/r^4. Then p_r=A(1-c^2)+B(3c^2-1), p_c/r=-2Bc, and
 |grad p|^2-rho g p_rho = -AB(1-c^2)^2+B^2(5c^4-2c^2+1).
Use |u|=r sqrt(1-c^2)|f| and angular moments to obtain exactly
 P' = (pi^2/8)(9 L-5 R),
 L=int_0^infty |f| J^2/r^5 dr, R=int_0^infty |f|^3 J dr.

## 3. Analytic comparison, not a finite-profile inference

Use nondimensional length units for the log-coordinate change s=log r, b(s)=r^(6/5)|f(r)|>=0, K(s)=r^(-13/5)J(r). Then
 K_s+(13/5)K=b^2, L=int_R b K^2 ds, R=int_R b^3 K ds.
Compact/rapidly decaying profiles give vanishing K at both ends, integrability of the displayed quantities and of K^(5/2). Multiply the ODE by K^(3/2), integrate, and put H=int K^(5/2). This yields
 (13/5)H=int b^2 K^(3/2) <= R^(2/3) H^(1/3)
by Holder. Hence H<= (5/13)^(3/2) R (zero case trivial). Another Holder inequality gives L<=R^(1/3) H^(2/3)<= (5/13)R. Consequently
 P' <= -(5 pi^2/26) int_0^infty |f|^3 J dr < 0
for every nontrivial profile in this class. Strictness follows because J accumulates positive mass wherever nontrivial continuous f is supported. Constants in this argument need not be optimal.
For amplitude k>0 multiplying the same profile, P' scales as k^5; the inequality is independent of the immediate viscous contribution, which vanishes for this instantaneous pressure-work derivative. This is negative initial recharge of the GLOBAL L3 pressure work, a different observable from the spatially weighted Bernoulli feed F in LOCK05–09. The critical L3 norm is dissipating at this state since P=0 and D>0. The result gives no uniform duration for P<0; nonlinear secondary circulation immediately leaves this class. No claim that arbitrary solutions reach this class or that arbitrary states with P=0 have P'<=0.

## 4. Global frontier

At any general state with P=0, section 1 still has the positive pressure-gradient-squared contribution; proving a signed cancellation needs the actual pressure Hessian, p_t and viscous response. In particular the restricted Hardy comparison above cannot be applied to arbitrary angular or poloidal profiles. If trying to use the LOCK13 filtered residual, include all forcing/cross terms in its momentum derivative; do not identify its pressure derivative with that of an isolated NS solution.
For any smooth nonzero finite-energy solution on [0,T), W=int |u|^3, the exact identity (log(1+W/nu^3))'=3(P-nu D)/(nu^3+W) shows that a uniform upper bound for the signed cumulative normalized work-minus-loss implies bounded L3. Then the established endpoint L3 continuation criterion of Escauriaza, Seregin and Sverak applies (2003, doi:10.1070/RM2003v058n02ABEH000609). The signed cumulative bound is NOT obtained here. Need an independent general dynamical estimate that covers possible changes in sign and shape, including the adverse LOCK08/09 examples and the LOCK10 non-solution balance control. No global proof.

## 5. Executed evidence

Actual local Python/SymPy run of the accompanying script: two exact symbolic angular identities; six exact rational polynomial radial profile comparisons (k=3,...,8, with (1-r^2)_+^k) using direct gradient/angular moments and the reduced expression; two log-coordinate checks; 512 seeded local algebra cases attempted for the positive squared pressure-gradient term (skip a zero velocity if sampled). The compact polynomial profiles have finite differentiability; the sign theorem itself applies to smooth compact radial profiles, and smooth approximants preserve strict signs of prototype integrals by continuity. The script output is arithmetic/initial-state evidence, not a computed PDE trajectory or theorem checker. Reproduce python research/challenges/ns_r3_vortex_lock14.py. Independent analytic review pending; native CORE NOT_RUN; universal regularity UNKNOWN. PR-only reproducibility CI, no new recurring campaign.
