# Fast moving annulus: exact phase-history migration and necessary fresh renewal
28 Dec 2026. **PROVED conditional cumulative requirement for actual same-fluid fast stages. OPEN upper bound of that requirement.** Uses 02c3aa4, 8624e31, d177a3a. No new physical storage account, no new simulation, no extra dissipation. Explicitly does NOT assume that old kinetic energy or phase memory is exhausted.

Assume one smooth R^3 unforced NS history with complete first record passages M_j=2^j Z0, a_{j+1}=b_j, Z<=2M_j, and for all sufficiently late j the actual fast scale gates of 02c3aa4 for fixed 3/4<p<1:
  K_j~M_j^(2p-1), Delta_j~M_j^(1-3p), Amax_j<=C M_j K_j^2.
Comparability constants uniform in j. These gates have not been derived from P_j alone. The following necessity is conditional on them, and retains internal off-record intervals in every stage.

## 1. Signed physical annular transfer
Let V_j=K_j Delta_j u(y/K_j,a_j+Delta_j s); original physical translation arbitrary. Use the same nonnegative bounded frequency weight m(lambda)<=lambda from 02c3aa4. Its positive F_m(V_j)>=c0/2 is already proved. Take sigma(lambda)=m(lambda)*1_{r^2<=lambda<=H^2} with one fixed sufficiently small r>0 and large H (or a smooth nonnegative taper). The test-slot low and high error estimates of d177a3a imply
  |F_m(V_j)-F_sigma(V_j)|<=C(r+H^-1), hence F_sigma(V_j)>=c>0.
Only the test slot is now truncated; the nonlinear donor is the FULL Leray force. The previous all-three-slot result separately shows the direct comparable-scale triads retain positive net signed transfer for suitably chosen same cut. Do not equate the two diagnostics. No altered evolution. Set Q_j=sigma(L/K_j^2) and gamma=(4p-3)/(2p-1) in (0,1).
  S_j(t)=K_j^gamma <u(t),Q_j u(t)>.
The spectral derivative yields exact
  S_j'(t)=2K_j^gamma<N(t),Q_j u(t)>-2nu K_j^gamma<Lu(t),Q_j u(t)>.
The original complex phases, all interacting slots, pressure (orthogonal to the solenoidal test), and actual viscosity are retained.

The actual rescaling gives
  Delta S_j+2nu K_j^gamma int_(I_j)<Lu,Q_j u>dt
       = K_j^(gamma-5) Delta_j^(-2) F_sigma(V_j) >= c1>0,
since gamma*(2p-1)=4p-3. On the existing physical energy budget,
  0<=2nu K_j^gamma int_(I_j)<Lu,Q_j u>dt
    <=C nu K_j^gamma int_(I_j)Z dt <=C nu M_j^(p-1).
This bounds the ACTUAL term in S_j's identity; it is not spent again in another master balance. Its sum is finite for fixed p<1. Further 0<=S_j(t)<=K_j^(gamma-2)Z(t)<=C on every actual stage, because sigma(lambda)<=lambda. A positive uniform late gain in this scale-normalized diagnostic therefore cannot accumulate as endpoint storage.

## 2. Exact migration at actual shared endpoints
Define the signed boundary migration
  D_j=S_j(b_j)-S_(j+1)(a_(j+1))
     =<u(b_j),[K_j^gamma Q_j-K_(j+1)^gamma Q_(j+1)]u(b_j)>.
The second equality uses the SAME physical endpoint, no restart. For N>J the exact telescoping law is
  sum_{j=J}^{N-1} Delta S_j =
    S_(N-1)(b_(N-1))-S_J(a_J)+sum_{j=J}^{N-2} D_j.
Thus
  sum_{j=J}^{N-2} D_j >= c1(N-J)-C_J.
The finite viscous term and bounded endpoint were retained. No sign assumed for each D_j. The operator difference is real signed and supported only in the union of the two neighboring relative annuli; its absolute operator norm is at most C K_j^gamma since K_(j+1)/K_j is bounded above and below. So D_j<=C K_j^gamma ||P_union u(b_j)||_2^2<=C. The sum requires a positive-density subsequence with a fixed positive D_j, not merely one large endpoint. Equivalently a linearly divergent migration cost appears at the critical normalized band weight. This is diagnostic necessity, not a physical dissipated energy account. The unweighted associated kinetic-energy scale K_j^(-gamma)~M_j^(3-4p) is geometric and summable, so the classical energy budget alone is not contradicted.

## 3. Freshness relative to the original datum or any fixed earlier anchor
For any fixed smooth anchor time a<T*, v(t)=exp(-nu L(t-a))u(a), r(t)=u(t)-v(t) is exact Duhamel of the same original full N on [a,t]. At late shared endpoint b_j,
  K_j^gamma ||P_union v(b_j)||_2^2 <= C K_j^(gamma-2s)||L^(s/2)u(a)||_2^2
for any fixed s>gamma/2 available at that anchor. This decays geometrically. The exact quadratic migration D_j(u)=D_j(v)+D_j(r)+2Re<v,operator r> includes the phase cross; it is not permissible to drop it on the basis of random phase. By bounded normalized total band mass, the absolute cross sum is also finite (the old factor has geometric square-root decay, the new factor is bounded). Thus the original heat memory, even with its coherent phase cross, cannot account for the necessary linearly growing migration. This holds for every fixed earlier anchor, without starting a replacement fluid.

## 4. Stronger finite-record-memory necessity
Fix an integer h>0 and use the ACTUAL moving old anchor a_(j-h). At b_j write
  v_j=H_(b_j-a_(j-h))u(a_(j-h)),
  r_j=u(b_j)-v_j=int_(a_(j-h))^(b_j) H_(b_j-t)N(t) dt.
This is decomposition of the same endpoint, not a restart or reset of the physical history. The boundary operator Q_j/Q_(j+1) is supported on |k|>=c_r K_j. The full A gate at the earlier actual record and heat contraction imply
  K_j^gamma ||P_union v_j||_2^2
      <= C K_j^(gamma-4) A(a_(j-h))
      <= C K_j^(gamma-4) M_(j-h) K_(j-h)^2
      <= C 2^(-(4p-1)h).
The last step uses M_(j-h)=2^-h M_j, geometric scale comparabilities and K_j^(gamma-2) M_j~1. There was no assumption about the dissipation of old modes; including their actual heat factors can only improve this bound. The total normalized band mass is bounded, so the exact cross and old corrections to D_j are uniformly at most C 2^(-(4p-1)h/2). Here C is independent of j and h (fixed r,H and uniform gate constants).

Take ONE fixed sufficiently large h so this error is <c1/4. Then, on the same long sequence of actual stages,
  sum_{j=J}^{N-2} <r_j,[K_j^gamma Q_j-K_(j+1)^gamma Q_(j+1)] r_j>
       >= (c1/2)(N-J)-C_J.
In particular a positive-density subsequence of late stages needs a genuine positive signed migration of the *fresh full nonlinear regenerated field* from the preceding h+1 stages, despite allowing the full coherent cross. Those windows overlap, with multiplicity at most h+1. If subsequently an additive integral cost is extracted from them, divide by that multiplicity; never treat these fresh histories as disjoint.

For example, the positive-density lower bound implies K_j^gamma ||P_union r_j||^2>=c on those stages. Unweighted Duhamel Cauchy with heat contraction then gives
  int_(a_(j-h))^(b_j)||P_union N||^2 dt >= c K_j^(-gamma)/(b_j-a_(j-h))
    >= c_h M_j^(2-p).
Since Z<=2M_j throughout each such window, the necessary normalized donor action is at least c_h M_j^(-p), still summable. This explains exactly why even disallowing unlimited *old* recycling does not yet exclude a self-regenerating chain at faster scales. No independent donor or dissipative budget was added.

## 5. Remaining obstruction
The new signed telescoping law proves a required non-summable normalized fresh migration in the conditional scale-conforming sector. It does NOT prove that full NS cannot finance it. Transfer from mutually compatible intermediate modes in the last finitely many stages remains possible as far as the existing bounds show; scalar geometric action costs remain finite. In the p->1 sector viscosity in the diagnostic need not be summable, and nonconforming stages need separate control. Need an independent full nonlinear phase-causal upper bound/contradiction for the actual fresh renewing modes, or a genuine same-fluid countermechanism. This is not a proof of global regularity; protected 3/4 D3 untouched.
