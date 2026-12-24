# DRNAS FINAL ENERGY CLOSURE — sequential signed ledger and exact terminal implication
24 December 2026. **Proof status: NOT a proof of global regularity.** The finite-energy contradiction is proved conditionally; the necessary uniform cumulative signed-source upper bound for unrestricted 3D Navier-Stokes remains open. This note consolidates the exact previously established stock identities, retains the mismatch slack, and removes any ambiguity about moving-interface quadrature. It introduces no claim of an independently available dissipation reserve.

## 1. Exact terminal implication, including any number of record doublings
Unforced full-space smooth incompressible NS, ν>0 and E(0)=E0 in (0,infinity). Full convention Z=||omega||², H=Z'/2, E=||u||²/2, E'=-ν Z. J_plus(t)=integral_0^t H_+²/Z³. While smooth, for s<t, Cauchy-Schwarz applied to positive log-enstrophy growth gives
    [log(Z(t)/Z(s))]_+²
        <= 4 (integral_s^t H_+²/Z³) (integral_s^t Z)
        = (4/ν) [E(s)-E(t)] [J_plus(t)-J_plus(s)].
Here E(s)-E(t) is the ONLY actual energy loss charged to that window. For nonoverlapping exact first hitting windows t_n with Z(t_n)=2^n Z(t_0), c_n=E(t_n)-E(t_{n+1})>0, J_n=J_plus(t_{n+1})-J_plus(t_n),
    c_n J_n >= a0=ν(log 2)²/4, sum c_n <= E0.
If J_plus(T-) is uniformly bounded by J_*<infinity and infinitely many such records occur before T, each J_n<=J_* and hence every c_n>=a0/J_*>0 (if J_*=0, no increasing record is possible). Summing forces infinite energy expenditure, contradiction. Equivalently a total J_* yields the direct bound
    sup Z <= Z(0) exp(2 sqrt(E0 J_*/ν)).
Smooth continuation in H¹ then rules out a finite singular endpoint. No eventual regularity of another weak branch is used.

Stronger exact necessary consequence: if infinitely many doublings did occur, then for any m<N,
    (sum_{n=m}^{N-1} c_n) (sum_{n=m}^{N-1} J_n)
      >= (sum sqrt(c_n J_n))² >= a0 (N-m)².
Since the same actual finite energy budget has vanishing tail as m->infinity, liminf_{N->infinity} (sum_{n<N} J_n)/N² = +infinity. Thus EVEN a quadratic-in-record-count total action upper estimate would suffice, not just a uniform constant. This is the discrete counterpart of FINAL-CLAIM-AUDIT.md. No record duration hypothesis.

Alternatively, set K=H-νZ²/(2E), W=EZ, M_p=max W, advancing product records j_p=K_+²/Z³ and zero elsewhere. Exactly W'=2E K, Q>1 iff K>0. The identical log/energy inequality holds for the record envelope M_p using j_p. A bounded W implies bounded L³ by interpolation, and the established ESS endpoint regularity theorem (DOI 10.1070/RM2003v058n02ABEH000609) then gives continuation; no assumed positive lower bound for E(T-). The product-action route discards H-positive but Q<=1 episodes.

## 2. Existing full signed spatial stock with all rebates retained
Use N=M_p/E, rho=log(M_p/M_p(0)), gamma=νZ/E, ell=2ν²N/E. N'/N=rho'+gamma>=0 and ell'/ell=rho'+2gamma>=0. Let χ=|u×omega|²−ell|omega|², η=(|u|²−ell)|omega|², η=χ+(u·omega)². S_B=N^-2 integral χ_+, S_C=N^-2 integral η_+, S_parallel=S_C−S_B>=0. The convex combination Sθ=(1−θ)S_B+θS_C (0<=θ<=1) cancels the paired internal rotation at θ=1. The actual pressure, strain, mixed diffusion and C\B terms are retained; all cutoff and convex-boundary-diffusion sinks have favorable sign, exactly as in SIGNED-TRANSVERSE-PARALLEL-EXCHANGE.md.

On actual advancing product records N=Z, K<=H_B−d0. With d0=νZ²/(2E), f_B=∫_B |omega|²/Z and D_B^mis=ν ∫_B |−Δu−(Z/(2E))u−(u×omega)/(2ν)|²,
    H_B−d0=Z² S_B/(4ν)-d0(1-f_B)-D_B^mis.
Define s_eff=[S_B−4ν{d0(1-f_B)+D_B^mis}/Z²]_+ there and zero off records. Then j_p<=Z s_eff²/(16ν²), s_eff<=Sθ. With Fθ=E Sθ²/(16ν³),
    Fθ' + j_p + Z(Sθ²−s_eff²)/(16ν²) <= E Sθ Sθ'/(8ν³).
This is an exact single energy-clock payment. The huge mismatch square is retained as nonnegative slack; it is NOT a second physical viscous dissipation reserve. The exact geometric and amplitude signs in SIGNED-MIXED-DIFFUSION-RECHARGE.md still apply.

## 3. Sequential finite-energy evaluation: smooth moving cutoff with a rigorous approximation bill
This addresses the user's request to follow small signed changes in chronological order, not infer intervals from snapshots. It is the SAME stock, regularized for actual numerical evaluation (no new open condition or changed dynamics).

Let f_epsilon(x) be the convex C¹ positive-part regularization with derivative Lipschitz:
    0                         if x<=0
    x²/(2epsilon)             if 0<x<epsilon
    x-epsilon/2               if x>=epsilon.
Then 0<=f<=x_+, 0<=x_+-f<=epsilon/2 on x>0, f'>=0, f''>=0 a.e. and x f'(x)>=f(x). Use dimensionally fixed epsilon in normalized variable x=χ/N² or η/N², and define S_B,eps=∫f(χ/N²), S_C,eps=∫f(η/N²), S_theta,eps=(1−theta)S_B,eps+theta S_C,eps. The difference S_C,eps−S_B,eps is still nonnegative.

Write x=χ/N² or η/N², Q=Qχ or Qη from the exact signed source excluding cutoff motion. Then T x=Q/N²−ell'|omega|²/N²−2(rho'+gamma)x with T=D_t−νΔ. Exact for each smooth gate:
    S_eps' + 2(rho'+gamma)∫ x f'(x)
            + ell'/N² ∫ |omega|² f'(x)
            + ν∫ f''(x)|grad x|²
       = N^-2 ∫ f'(x) Q.
Convexity ensures the normalization payment is at least 2(rho'+gamma) S_eps. The cutoff and boundary-diffusion smoothed terms are explicitly nonnegative. At theta=1 the internal rotational transfer has already canceled inside Q_eta before applying f'; it is not split into allegedly independent payments. On T³ use normalized volume, and on R³ the error has a rigorous finite-energy volume bound: both positive regions lie inside {|u|²>ell}, of volume <=2E/ell. Thus
    0<= Sθ−S_theta,eps <= e_eps(t)=epsilon E/ell = epsilon E²/(2ν²N).
(The same bound holds for common normalized spatial measure.) Since N>=N(0)>0,
    integral_0^t Z e_eps² dt <= epsilon² E0⁵/(20ν⁵ N(0)²).
Proof: e_eps²<=epsilon² E⁴/(4ν⁴ N(0)²), use E'=-νZ and integrate E⁴ exactly. Hence the smoothing error is paid by a finite explicit energy-clock term, NOT an additional dissipation account. The estimate is valid on every smooth prefix.

For any fixed β>0, s_eff<=Sθ<=S_theta,eps+e_eps. Define
    F_eps=(1+β) E S_theta,eps²/(16ν³),
    R_eps=Z[(1+β)S_theta,eps²+(1+1/β)e_eps²−s_eff²]/(16ν²) >=0.
Then
    F_eps' + j_p + R_eps
        <= (1+β) E S_theta,eps S_theta,eps'/(8ν³)
             +(1+1/β)Z e_eps²/(16ν²).
The last term has the explicit finite integral above; no sharp moving interface sign certification is assumed. Substitute the exact gate derivative to retain normalization, moving cutoff, and smooth boundary diffusion with their correct coefficients and the single signed inner source. This shows how to follow chronological signed increments with a controlled finite error when evaluating the SAME physical stock.

## 4. Chronological readout protocol
For each accepted time window use actual parent/checkpoint linkage, common epsilon (several fixed positive values for sensitivity), same pressure Poisson field, actual signed Qchi/Qeta and f' weights, actual mixed gradient term and f'' boundary sink. Record raw and normalized stocks, E(s)−E(t), rho and gamma clocks, defect D_B^mis, s_eff, H/K/Q, each Q split, and the balance residual of the exact displayed equality. Integrate time-dependent terms with matched spatial/temporal controls; for the record measure integrate rho increments consistently (rho is AC on smooth prefixes). Include all accepted steps or sufficiently resolved quadrature for each window and verify change on dt/2; do not identify a sparse trapezoid estimate with a certified integral. For an exact continuum theorem take the inequality above; no numerical error certificate is being asserted here.

## 5. The single remaining obligation
All terms except the signed interior source have the proved favorable sign or finite energy bill in this ledger. What is missing is a per-fixed-datum estimate, uniform on arbitrary smooth prefixes, controlling the weighted joint source of Qchi/Qeta AFTER the known mismatch, normalization, cutoff and mixed-diffusion compensations, sufficient to bound j_p or at minimum O(1+rho²) on such prefixes. A bound for full J_plus would be stronger. Neither finite energy alone, instantaneous cancellation, nor finite simulated saturation supplies this inequality. No double-counting or new unproved substitute is declared a closed lemma. The terminal contradiction in section 1 is rigorous IF the missing bound holds; it is not yet a proof of global regularity.
