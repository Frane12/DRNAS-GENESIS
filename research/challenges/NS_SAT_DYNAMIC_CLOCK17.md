# ORCH17 — dynamic strain threshold from live Fourier / Duhamel evidence

This is a quantitative bridge, not a new unconditional regularity theorem. Same unforced incompressible R3 system, viscosity 1, same packet neighborhoods and Fourier normalization as ORCH07–10. All conclusions are conditional on the analytic premises and the standard local smooth continuation argument; these premises need independent mathematical review. No periodic data are imported.

## Time-uniform estimate for the previously admitted neighborhoods

On an existing smooth interval write v for the heat reference, w=u-v, X=X_-1(w), Y=X_1(w), C(t) for the nonnegative explicit heat-product coefficient and r for the full residual norm. Let H(t)=int C, H(infty)=J/a or less. ORCH07/10 give

    X' + c Y <= C X + r, c=1-b-a>0,
    X(0)<=epsilon, int r<=F, int exp(-H)r<=W,
    exp(H)<=B, Xstar=B(epsilon+W)<b.

The weighted first-crossing argument implies X<=Xstar. Multiply by exp(-H), integrate and discard the nonnegative terminal term:

    c int exp(-H) Y <= epsilon+W.
    c int Y <= B(epsilon+W)=Xstar.

Independently, ordinary integration gives

    c int Y <= epsilon+F+(J/a) Xstar.

Take the smaller of these two valid bounds, Ycap. In particular Ycap<b/c. Both bounds are uniform over all existing smooth intervals, with the full residual and all frequencies included. There is no sampled-time inference.

For the heat reference packet i, the Fourier convention makes int_0^infty X_1(v_i)dt = X_-1(v_i(0)). The support satisfies |xi|>=L_i, initial mass m_i L_i and polarization norm <=A=1+delta. Thus the reference clock Vcap<=A sum_i m_i, by triangle inequality. Hence

    int_0^T X_1(u)dt <= Vcap+Ycap = L.

Set the dynamic threshold M(t)=X_1(u(t)), K(t)=M(t)/(1+Z(t)) in normalized units. Fourier inversion gives ||S||_op,lambda2^+ <= X_1(u) (pointwise in space), so the ORCH16 excess tail is zero with this particular threshold. The relevant weighted clock is

    int K(t) Z(t)dt <= int X_1(u)dt <= L.

Betchov gives P<=2 M Z; hence G=int (P-D)_+/(1+Z) <=2L. On the existing smooth interval, log((1+Z(T))/(1+Z(0)))<=G, so

    1+Z(T) <= (1+Z(0)) exp(2L)
             <= (1+Z(0)) 2^ceil(3L).

Use ln2>2/3 for the outward exponent. This supplies a quantitative version of the already conditional packet continuation criterion, and a concrete instance of a nonconstant K with finite weighted clock. It does NOT enlarge those neighborhoods or show that the full Fourier gradient clock is bounded for arbitrary data. Choosing M this way is only useful where the time bound on X_1 is independently available.

## Executable test

Run the three existing pinned R3-POLARIZED10 workers (six cases) through the existing SAT orchestrator, then the ORCH12 consumer, then ORCH17. Reconstruct the complete source catalog and native selection/optimality certificates through ORCH12's independent replay, recheck all four live parent relation receipts and strict boundary, and bind source row, domain, assumptions and receipt hashes. Recompute the heat-pair J and selected full F/W from all ordered interactions, positive dissipation, strict margin and both clock bounds as rationals. Preserve the reference construction and original radius.

Ten affine queries per case, eight entailed under explicit analytic assumptions and two expected UNKNOWN without dissipation or reference controls; expected counts are tests, not observed results. Reconstruct and replay native SAT/UNSAT plus rational certificates for every graph edge. Parent premise subsets checked before import. Reject foreign domain, weakened assumptions, missing parent receipts and foreign source. Continue independent cases on failures, block integration if regression fails. Analytic steps such as integrating factor, Fourier inversion, Sobolev continuation and Betchov are documented and remain subject to independent review; the affine kernel is not an arbitrary PDE compiler.

No separate schedule, no CDCL fallback or proof-memory promotion. The open question is how to obtain a time-integral bound for arbitrary admissible R3 data (or an alternative sufficient criterion). Universal regularity remains UNKNOWN.
