# DRNAS YO-YO — RAW08 direct-F positive-excursion restart 18
17 December 2026. Prewrite HEAD 4007bc7934c224dd3e3d22c27080005182014695. Additive to RAW-REVISION08, signed near reduction17 (5c7dbbf45a13f0f60e74ed68e11247b0a105154b), TAIL-POOL09 and concurrent material compression REV3.26 (6c373078, indexed 4007bc79). One changed mathematical route: obtain the two-octave tail contraction DIRECTLY from the F equation instead of paying a parent endpoint in the Z-memory and then summing that payment. No new filter, no refitting, no bibliographic novelty claim. No new DNS.

## 1. EGZAKTNO R3: direct restart inequality
Smooth unforced solenoidal finite-energy NS on [0,T), T<infty, nu>0, real H^s initial data s>5/2, sufficient regularity/decay, unitary Fourier transform with radian wavevector and physical L2 norms. Keep K as spectral cut (not material energy), W=clip((|xi|^2-K^2)/(3K^2),0,1), B=F_(K/2)=||P_{>=K/2}u||2^2/2, F=<u,Wu>/2, Z=F-rho B, rho=1/16, tau=1/(nu K^2), alpha=2nu K^2, h=1-exp(-2). All suprema over the same fixed smooth prefix. B*=sup B, F*=sup F. If B*=0 all tail energies vanish and the following normalized quantities are set to zero.
The exact full NS spectral balance is F'=J_W-nu D_W, J_W=-<Wu,(u.grad)u>, D_W=<grad u,W grad u>>=2K^2 F. Leray/pressure cancels in this global solenoidal test, not in material traction. Thus
    F(t) <= exp(-alpha(t-s)) F(s)+int_s^t exp(-alpha(t-r)) J_W(r) dr.
Define A_K as sup of the positive part of this SIGNED integral divided by B*, over EXACTLY the eligible RAW08 windows: 0<t-s<=tau, Z>0 on the interior. Empty class gives zero. This uses the direct-F source and alpha, not the original P_rho and lambda. It is not the previous S_K. In particular do not replace the integral by integral of positive part of J_W.

For t with Z(t)<=0, F(t)<=rho B*. For t with Z(t)>0 let a be the left endpoint of the connected positive excursion containing t, possibly a=0. If t-a<tau, use [a,t]; F(a)<=rho B* when a>0 (continuity gives Z(a)=0), or F(a)=F(0) if a=0. Thus F(t)<=max(rho B*,F(0))+A_K B*. If t-a>=tau, use [t-tau,t], an eligible window, giving F(t)<=exp(-2) F*+A_K B*. This remains valid with a zero at the left endpoint. t=0 is handled separately by F(0). Taking supremum (no assumption that a maximum is attained) gives, with x=F*/B*, x0=F(0)/B*,
    x <= max(rho+A_K, x0+A_K, exp(-2)x+A_K).
Hence
    F* <= max((rho+A_K)B*, F(0)+A_K B*, A_K B*/h)
       <= F(0)+B* max(rho+A_K,A_K/h).
This is a scalar comparison consequence of the actual F inequality. No monotonicity of B,F,Z, no repeated parent endpoint cost, no reset of the energy budget. Unlike summing each short interval's bound as if all were fresh positive excursions, the initial parent term is paid only at a true restart. The exponentially damped full-window case is a self-bound of the SAME F*. Units: B,F physical energy L^5/time^2; J energy/time; A_K dimensionless.

## 2. UVJETNO R3: weaker sufficient near-band obligation for the SAME continuation conclusion
Use exactly reduction17's fixed Q=K0^(1/3)K^(2/3)<=K/2 for K>=8K0, a=P_{<Q}u, b=u-a, J_near=-<Wu,(b.grad)b>, J_far=J_W-J_near. Its direct-W commutator estimate gives, for the single fixed solution and nu>0,
    e_K := sup_(eligible I) int_I |J_far|/B* <= (16/(3 sqrt(6)pi)) sqrt(K0/nu) sup_I sqrt(int_I Y) -> 0,
where Y=||grad u||2^2 and int_0^T Y<=E0/nu. All I lengths <=tau, so absolute continuity in time gives uniform o(1) over those windows without a rate or a uniform family estimate. Use the same signed near metric N_K from reduction17, with kernel exp(-alpha(t-r)) and B*. Then A_K<=N_K+e_K. No assumption of small B*, and no new pressure/energy account.
Let M_L=L sup_t F_L(t)/nu^2 for the SHARP tail F_L. Since F_(2K)<=F and B*=F_(K/2)*,
    M_(2K) <= 4 max(rho+A_K,A_K/h) M_(K/2)+2K F(0)/nu^2.
Here F(0)<=Y(0)/(2K^2), so last term <=Y(0)/(nu^2 K)->0. If limsup_dyadic N_K < min(1/4-rho,h/4), strict uniform contraction follows for all sufficiently large dyadic K; two octave subsequences iterate independently, initial terms finite and additive errors vanish. Thus M_K->0. Under TAIL-POOL09 hypotheses this is sufficient for H1 continuation (its threshold 5000000 pi^2/412923), exactly as the original RAW08 route concludes.
Since h>3/4 (e^2>4), with rho=1/16 the new sufficient obligation is
    limsup_(dyadic K->infty) N_K < 3/16 = .1875.
The prior .0538330272156707 (reduction17) was sufficient to prove the ORIGINAL S_K threshold after a conservative parent payment. The new .1875 is 3.48299194 times that margin, for the SAME N_K but by a DIFFERENT direct tail recurrence; it does NOT imply the original strict S_K threshold, is not a measured improvement of any trajectory, and is not an unconditional bound on N_K. Keep original RAW08 threshold .1163330272156707 unchanged. No general R3 regularity proof. The actual signed near contribution still has to be controlled on the same fixed-data trajectory.
For orientation only, the direct recurrence with A_K>=0 admits a simple rational version: exp(-2)<1/4 gives max(rho+A_K,4A_K/3); the same strict .1875 obligation follows exactly without decimal decisions. Nothing is gained by adding the material compression cost to this spectral estimate: that would charge the original energy law twice. Material K, signed pressure work, marker-gradient compression and B_hi record production are different observables; their same-trajectory quantitative bridge remains open. This is an alternative sufficient spectral P0 route, not a proved equivalence with B_hi.

## 3. Negative scalar control and executed finite algebra check
To see the limitation of the parent restart comparison itself, normalize B*=B=1 and alpha=2, tau=1 (dimensionless time). For 0<delta<=1 take F(t)=t/(4 delta) up to delta, then F(t)=(1/4)exp(-2(t-delta)). The abstract source J=F'+2F is positive before delta and zero after. Z first becomes positive at a=delta/4. Over eligible windows its maximum signed direct-F memory is exactly A=1/4-rho exp(-3 delta/2), reached on [a,delta]; before delta the integral increases with end time and decreases with start time, after delta it decays. As delta->0, A->3/16 from above while F*=1/4 and F(0)=0. Thus a cap based ONLY on this scalar comparison cannot in general force strict contraction at the boundary, or enlarge the threshold uniformly. This is NOT a Navier-Stokes trajectory (constant B and imposed scalar source); no counterexample to R3 or actual RAW08 criterion.
Executed exact integer comparison (all quantities in units 1/64, q=1/4 conservative heat factor). Reproduce with plain Python:
    total=premises=fail=strict=0
    for f0 in range(65):
        for f in range(f0,65):
            for a in range(65):
                total+=1
                if 4*f<=max(4*(4+a),4*(f0+a),f+4*a):
                    premises+=1
                    fail+=int(3*f>max(3*(4+a),3*(f0+a),4*a))
                    strict+=int(a<12 and max(3*(4+a),4*a)>=48)
    assert (total,premises,fail,strict)==(139425,96611,0,0)
This verifies only the finite scalar implication and rational threshold, not the actual PDE time inequality or the universal near bound (those are respectively derived and OPEN). Numerical scalar A at delta=.1,.01,.001,.0001 is .19620575147,.18843050377,.18759367972,.18750937430; analytic formula, not DNS. No new N/dt convergence claim.

## 4. Operations and anti-loop checkpoint
Read canonical priority, #300 comment 7791056260, #416, RAW08 original, reduction17, TAIL-POOL09, RAW-RESERVE09, RAW-MID-BAND11, RAW-TRIAD-ABSORPTION09, ENERGY-PAID-RENEWAL-LIFETIME and current REV3.26, current global ledger. Main 4007bc79 indexed the concurrent 6c373078 compression result (402 distinct nodes in read, 7 open priorities); new material results are already recorded there, not a new independent experiment. The action bound is separate and its shear control forbids inferring spectral renewal from compression. Did not edit the index or repeat any previous numerical audit.
Actual Actions list 20 recent plus queued and in_progress (both empty) and five scoped GEOMETRIC23–EPSILON27 runs 49648202110/49648784770/49649696068/49654108754/49660793690: unchanged 14/10/17/12/1 successes, 54/54 unexpired artifacts, IDs checked and not counted as new. Latest continuation 49960039050 job153992765863 skipped; log download attempted returned 404 BlobNotFound. Old orchestrator 49959347987 job153990944416 failed at priority assertion (actual log retrieved), two other jobs success and one skipped; old failure predates existing 66c9dcdc repair. No new successful CI after the fix, no retry at stale SHA. Latest artifacts 17072824842,17072604286,17072559249 already audited in earlier cycles; no new archive bytes or full-state late-record fields found in scoped checks, 18 RAW08 interior windows still unverified. Clock coverage unchanged; no independent matched-Re different nonlinear phases/full coherence or signed pressure on same late record windows newly identified. CORE NOT_RUN, new DNS NOT_RUN; no registered targeted dispatch used. No new PDF, no schedule change, no proof admission.
Next single priority: bound or falsify limsup N_K<3/16 with actual near-band signed work on full late-record critical windows, not the older more restrictive surrogate. Need uniform fixed-data R3 argument, not another scalar ledger or repeated amplitude fit. R3 OPEN.
