# DRNAS–Tao: exact signed discrimination of operators
28 Dec 2026. **Exact identities and local operator counterexample; global NS regularity OPEN.** CORE analytic audit. The numerical finite cascade comparison is separate. No extra dissipation allocation; protected 3/4 D3 unchanged.

Primary source: T. Tao, [Finite time blowup for an averaged three-dimensional Navier–Stokes equation](https://arxiv.org/abs/1402.0290), Definition 1.4, Theorem 1.5, Definition 3.1, Theorems 3.2–3.3, equations (4.1), (6.3)–(6.5), Proposition 6.3. See also the [international comparison](../dynamic_reciprocal/causal_segment10/INTERNATIONAL_THEOREM_COMPARISON_TAO_CD_BP_LD.md). The theorem's averaged operator is a particular bounded average of transformed NS bilinear forms; its local cascade representation is not the physical pointwise convection tensor. Do not equate arbitrary conservative ODEs with this construction.

## 1. Exact signed extra force

On a smooth solenoidal finite-energy prefix write L=-Delta, Pi=Leray, T=u tensor u, N=B(u,u)=-Pi div T, C=the actual Tao cascade operator in the sign convention u_t+nu Lu=C(u,u), F=C-N. Both operators have kinetic cancellation, so <F,u>=0 and div F=0. The forced physical representation is u_t+(u.grad)u+grad p+nu Lu=F, Lp=partial_i partial_j T_ij. This p is the pressure of the **physical convection representation**, not an assertion that the averaged operator itself has the local physical stress form.

For U=||u||_2^2, Z=||grad u||_2^2, A=||Lu||_2^2:
  U'=-2nu Z;
  Z'=2<Lu,N>-2nu A+2<Lu,F>;
  A'=2<Lu,LN>-2nu||grad Lu||_2^2+2<Lu,LF>.
The forcing terms are signed and need not vanish. Where denominators are nonzero, the extra derivative of 1/Z is -2<Lu,F>/Z^2; of log A is 2<L^2u,F>/A; of Z^(5/4) is (5/2) Z^(1/4)<Lu,F>. For a general external force f use its solenoidal part Pi f here, with U' additionally 2<u,Pi f>; the gradient part of f is absorbed into p. Tao has no total kinetic work, not no local work.

Writing G_ij=partial_j u_i and omega=curl u,
  (D_t-nu Delta)G=-G^2-Hess p+grad F,
  (D_t-nu Delta)omega=G omega+curl F.
The symmetric and skew parts gain sym grad F and skew grad F respectively. The exact material stress equation gains F tensor u+u tensor F:
  (D_t-nu Delta)T=-grad p tensor u-u tensor grad p-2nu sum_i partial_i u tensor partial_i u+F tensor u+u tensor F.
For the scalar pressure operator R(T)=L^(-1) partial_i partial_j T_ij,
  (D_t-nu Delta)p=R((D_t-nu Delta)T)+[u.grad,R]T.
Thus extra pressure evolution is R(F tensor u+u tensor F), and extra time derivative of its Hessian is Hess R(F tensor u+u tensor F). In a material Hessian evolution, the commutator [u.grad,Hess]p remains. No pressure force is deleted: <grad p,u>=0 does not imply <grad p,q_h>=0.

## 2. Same actual kinetic clocks and record, not new energy

Use the original actual first-passage stages I_j=[a_j,a_(j+1)] with M_j=Z(a_j), E_j=int_I Z, A_*=max_I A, d=(M_j^3/A_*)^(1/4), b_j=E_j A_*^(3/4)/M_j^(5/4), b_j^0=E_j A(a_j)^(3/4)/M_j^(5/4). These algebraic relations and the ordinary kinetic tail U(a_j)-U(a_(j+1))=2nu E_j are unchanged. The stage record and its time, and A(a_j), A_* are now determined by the MODIFIED Z', A' above. In particular:
  log(A(b)/A(a))=int [2<Lu,LN>-2nu||grad Lu||_2^2+2<Lu,LF>]/A dt.
For locally absolutely continuous A the running maximum increases only on the active record with A'>0 a.e. Hence its evolution has the same *joint* remaining term; one cannot propagate A_* using the unforced A' or omit F during an active record. The normalized active integral int Z A^(3/4)/M_j^(5/4) still has the same definition; source identities through Z^(5/4) retain the extra term. Clock algebra alone does not distinguish the two operators.

Adjoint orientation: if q(t)=Phi(t)-alpha(t)u(t) is a projection off u, <F,q>=<F,Phi> exactly, not zero. Its temporal equation uses the actual modified u_t; therefore moving projectors, normalization and diffusion gates must not reuse unforced derivative formulas.

## 3. Annular regeneration and selective critical price

Fix a true solenoidal Fourier annulus Q, radius K, terminal e=Q u(b), E=||e||_2^2; phi(t)=exp(-nu(b-t)L)e. If the old heat pairing is at most theta E, theta<1, the exact Duhamel inequality is
  (1-theta)E <= int <N,phi> + int <F,phi>.
For the physical donor use the original Cauchy/Hölder/heat estimate
  |int <N,phi>| <= C nu^(-1) K^(-1/2) E^(1/2) D^(2/3),
with D=int D3, under the annular hypotheses and the original normalization. Consequently
  D^(4/3) >= c nu^2 K/E * [(1-theta)E-int<F,phi>]_+^2  (E>0).
This is a signed correction, not an assumed positive F action. The analogous high-speed split must retain the actual low-speed term and subtract the F pairing before applying the physical high-speed bound. One may not apply the original *N-only* annular lower bound with C in its place using merely energy cancellation.

However the lower price itself is not a discriminator: a separate estimate for Tao's ACTUAL local cascade can restore its form, with operator constants. In the annular situation only finitely many comparable wavelet scales contribute, and the trilinear coefficients have size O(K^(5/2)). An L2-normalized wavelet at scale K has L^(9/8) norm O(K^(-7/6)). Two such donor estimates and the L2 test coefficient give
  |<C(u,u),phi>| <= C_C K^(1/6) ||u||_9^2 ||phi||_2.
Use the same heat integral and ||u||_9^3 <= C D3/nu (Sobolev on |u|^(1/2)u) to recover D^(4/3)>=c_C nu^2 K E for a genuine fresh event. In the low-speed split one donor coefficient is O(H K^(-3/2)), the other O(K^(-1) sqrt Z), so low pairing is O(H sqrt Z ||phi||_2); the high-high contribution is controlled by the true high-speed L9 norm with a smooth cutoff. Constants depend on the fixed operator and cutoff; no arbitrary averaged operator conclusion from energy alone. The conditional fixed event cost for KE>=c0 therefore does NOT by itself contradict Tao. A uniform budget, non-overlapping events, and verified lower mass/freshness remain necessary. No extra D3 is booked here.

## 4. Fresh donors, Gram and original Rsharp

For any actual anchor a, v=H_(t-a)u(a), r=u-v=r_N+r_F with
  r_N=int_a^t H_(t-s)N(s)ds, r_F=int_a^t H_(t-s)F(s)ds.
Both are from the same modified history, no reset. Fresh tensor r tensor r has NN, NF, FN, FF terms. The two-time Gram likewise includes both cross terms, and the cubic pressure-Duhamel contraction has all eight ordered N/F choices. The true threshold test Hbar applied to r is still formed from the actual u. Any Gram cancellation from a spatially constant scalar test still applies to the gradient vs solenoidal pair, but does not remove any of these mixed products. The stress evolution of r gains F tensor r+r tensor F in this representation.

Keep exactly the original record M=max Z, h=h0(M/Z0)^(1/4), w=(1+log(M/Z0))^(-1), q_h=(|u|-h)_+^2 u/|u|, S_h=int (|u|-h)_+^3/3, J_h=int (|u|-h)_+^2, D_h=nu int grad u:Dq_h grad u and P_h=-<grad p,q_h>. On the forced actual history:
  d(w S_h)+w D_h dt+dB_mem=w(P_h+<F,q_h>)dt,
  dB_mem=(w^2 S_h+wh J_h/4)dlog M.
The chain rule includes the full record variation, also in off-record returns; the test at zero is defined continuously.
  Rsharp_N=int w P_h dt-B_mem=Delta(w S_h)+int w D_h-int w<F,q_h>.
For Galerkin the additional signed e_G (see original common-object note) must be retained separately. The original signed residual R_N=Rsharp_N-int w P_paid is an algebraic identity if the same physical pressure partition is used, but its prior finite paid estimates may rely on the actual unforced evolution and must be rechecked. Do not transfer them merely because U' is unchanged. If a sequence of genuine disjoint events has a fixed selective critical cost controlling D_h, and Rsharp were uniformly bounded, then the signed extra F action would have to pay the divergent weighted cost (assuming the usual record weight bounds and nonnegative endpoint storage). This is a CONDITIONAL implication, not a measured integral or proven sign on the theorem's singular trajectory.

## 5. First structural separation, and what is not established

The first nontransferable identity is C(u,u)=-Pi div(u tensor u). It fails as an operator identity even on smooth finite-energy data. In particular for actual Tao fixed, band-separated Schwartz wavelets, translating a bandlimited physical pressure-positive field to infinity preserves physical P_h while every finitely relevant wavelet coefficient tends to zero and the local cascade output tends to zero; hence <C(u,u),q_h> cannot identically equal P_h. No analogous translation invariant local stress representation for the given fixed cascade may be assumed. The first missing term in the original critical entropy proof is precisely <F,q_h>. This does not show a particular quantitative bound fails at its first chronological record on the actual theorem path.

Theorem 3.3/Proposition 6.3 gives a singular trajectory for the specific local cascade (hence an averaged NS operator under the theorem's hypotheses), not for original B. On the local cascade the H1 continuation implication follows from the actual dyadic wavelet coefficients: finite overlap and L2-normalized dilation yield for s>=1
  ||C(u,u)||_(H^(s-1)) <= C_s ||u||_(H^1)||u||_(H^(s+1/2)).
High scales use one coefficient bounded by H1 times lambda^-1, summation of the other in H^(s+1/2); low scales use bounded L2 and the small dilation factors. Interpolation gives the H^s energy nonlinear bound C ||u||_(H^1)||u||_(H^s)^(1/2)||u||_(H^(s+1))^(3/2), absorbed in nu times the H^(s+1) norm by Young. Thus bounded H1 on a finite prefix yields bounded higher regularity and continuation for this operator. Its proved finite-time blowup necessarily has unbounded Z and infinitely many dyadic first records, while <u,F>=0 always. The theorem's cascade transition times are not automatically DRNAS first-passage stages or actual annular events satisfying every DRNAS gate. The fact of regeneration by C with no net kinetic production does not uniquely attribute every regeneration to F alone nor establish an explicit sign for F on the full singular path.

The exact local real-even packet test and finite-grid measurements are documented apart from this ledger. A single finite cascade truncation is NOT the infinite continuum blowup of Tao. The literal Table 1 transcription and equation-consistent coefficients must be kept separate. No inference of original NS global regularity from structural discrimination.
