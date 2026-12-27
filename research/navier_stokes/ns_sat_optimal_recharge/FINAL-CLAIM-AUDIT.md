# DRNAS YOYO — final claim audit and superquadratic record-debt test
24 December 2026. **Status: global regularity NOT established.** This note verifies the terminal continuation argument, strengthens the necessary high-sector condition for a hypothetical singularity, and states precisely what is not proved.

## 1. Target and conventions
Unforced incompressible NS on R³, smooth divergence-free rapidly decaying initial data, fixed nu>0. Let T* be the maximal strong lifetime; all identities below hold on smooth prefixes, not at/after a presumed singularity. E=||u||²/2, Z=||curl u||², H=Z'/2=P-D, E'=-nu Z. Exclude the zero solution, which is trivial. On a nontrivial smooth prefix E,Z>0; zero energy at an earlier time implies the zero continuation. The official positive R³ problem is Fefferman's condition (A), https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf. The aim here is the unforced case, not forced counterexamples.

## 2. Exact record criterion and a stronger necessary divergence
M(t)=max_{0<=s<=t} Z(s), rho=log(M/M(0)). On compact smooth prefixes M and rho are absolutely continuous. For almost every t, M'=Z' at an advancing record, and otherwise M'=0. Define j_rec=M'^2/(4 M³) (zero off advancing records). Then pointwise rho'=2 sqrt(j_rec Z) on records and zero off records. For s<t<T*,
    [rho(t)-rho(s)]² <= 4 (integral_s^t j_rec) (integral_s^t Z)
                      = (4/nu) (E(s)-E(t)) (integral_s^t j_rec).
This is one Cauchy-Schwarz use of the actual energy loss, not an additional dissipation account. Finite record action bounds M, hence the H¹ norm; standard strong local H¹ theory continues the branch with lifetime depending on the H¹ bound and nu, so no finite-time obstruction. Finite full J_plus implies finite record action; the converse is not asserted for general off-record behaviour.

Stronger: if a finite T* is singular, H¹ continuation implies M(t)->infinity, and E(s)-E(T*-) ->0 as s->T*, since the energy is decreasing and bounded below. For every fixed s<T*, divide the inequality by rho(t)² and let t->T*:
    liminf_{t->T*} [integral_0^t j_rec]/rho(t)²
           >= nu/[4(E(s)-E(T*-))].
If the denominator is zero already, the energy identity precludes further positive Z on that interval. Otherwise let s->T*, obtaining
    lim_{t->T*} [integral_0^t j_rec]/rho(t)² = +infinity.
Thus even an O(1+rho²) upper bound for record action on a hypothetical finite-time singular branch would suffice for continuation. It need not initially be a constant independent of rho. Equivalently, on any sequence of successive exact doubling windows, nonzero energy losses e_n and record actions j_n obey j_n e_n >= nu(log 2)²/4, sum e_n <= E(0). The same finite-energy tail argument yields (sum_{n<N} j_n)/N² -> infinity if infinitely many doublings occur. These are exact necessary conditions for breakdown, not a proof that it cannot occur.

## 3. Apply this to the actual high-transverse signed source, without double-spending
Use v=u_t+nu m u, m=Z/(2E), C_v=||v||²/2+nu² E m²/2, Gamma=C_v/M² (as in dynamic-analysis/README.md). Independently rechecking the differentiation:
    v_t=nu Delta v-Leray[(u·grad)v+(v·grad)u]-nu m v-nu² m c+nu m' u,
    <u,v>=0, <grad u,grad v>=E m'=H+nu mZ,
    C_v'+nu||grad v||²+2nu m C_v=-<v,Sv>.
The cancellation uses <v,c>=E m', not a bound for an independently chosen tensor. Pointwise source partition A={|u×v|² <= (theta nu²/E) Z |v|²}, 0<theta<1, B=A^c. Integration by parts gives -<v,Sv>=-integral (u×v)·curl v. Young on A consumes at most theta nu||grad v||²+nu m C_v. Thus
    Gamma' +(1-theta)nu ||grad v||²/M² +nu m Gamma +2rho' Gamma <= S_B(t)
    S_B(t) = -M^-2 integral_B (u×v)·curl v.
On advancing records ||grad v||²/M² >= H²/Z³=j_rec by the exact <grad u,grad v> and Cauchy-Schwarz, with m>=0. All remaining left terms are nonnegative; no second use of the temporal gradient or damping is made. Therefore, for the cumulative SIGNED source A_B(t)=integral_0^t S_B:
    A_B(t)+Gamma(0) >= (1-theta)nu integral_0^t j_rec.
A finite singular lifetime requires
    A_B(t)/rho(t)² -> +infinity.
In particular a uniform upper bound A_B(t) <= C(u_0,nu,T*)[1+rho(t)²] is enough to rule out a finite-time blowup. This permits many signed recharge episodes, and a growing cumulative source. It is weaker than requiring an absolutely integrable source, but it is NOT yet established. One cannot infer it merely from E'<0, bounded finite-dimensional SAT panels, pointwise near-perfect alignment, or the absence of a numerical singular candidate. No proof of the bound is claimed. In this note S_B(t) denotes the high-transverse source for v, not the previously named nonnegative omega-sector storage.

## 4. Audit of the strongest related results
- The completed-square identity H=B_L/(4nu)-nu Z²/(2E)-L (B_L=||Leray(u×omega)||²) and viscosity elimination are exact. The smooth R³ initial-field construction in CONTINUUM-STATIC-NO-GAP.md removes any universal positive static delta floor even at fixed E,nu. It provides no singularity and no time-uniform statement.
- The near-optimal exact periodic 2.5D shear class in optimal-family-test/README.md has analytic late H<=0 and lifetime J_plus<=C epsilon. Its planar shear has zero nonlinear self-replenishment. Localization to R³ was only for instantaneous quantities. Transferring its late-time result to arbitrary unrestricted fields or localized finite-energy 3D trajectories is not justified.
- The finite exact rational panels and finite CORE certificates do not certify the continuum. Older reported 108 witnesses lack original reproducible coefficient specification; they remain unverified. Spatial/time convergence is local to the accepted numerical interval. Numerical saturation of J_plus does not quantify the above signed source for all smooth data.
- The finite-energy budget alone allows a scalar growth profile e.g. Z=(T-t)^(-1/2), E(t)=E_T+2nu sqrt(T-t), H=Z'/2, satisfying the energy identity, finite total loss, and divergent action. This is a scalar consistency check, NOT a dynamically realizable NS example. It explains why these aggregate identities alone cannot close the proof. Only the full dynamics can exclude the corresponding recharge.

## 5. Conclusion
The record continuation step and the superquadratic necessary signed-source debt are proved. The required upper bound from unrestricted nonlinear 3D dynamics is open. Do not promote the DRNAS regularity status or make a Clay claim. Focus the next analytic attack on whether the joint signed high-transverse source can grow faster than quadratic in log M before any finite candidate singularity, using the existing ledger, not double-counting reserves. This is a sharpened sufficient criterion with an exact implication; the open estimate remains explicitly open.
