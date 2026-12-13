# BRIDGE-OCCUPATION04 — occupation measure and energy-paid weighted renewal
13.12.2026. Continuation of BRIDGE-MOVING-DONOR02, BRIDGE-MOVING-RENEWAL03, BRIDGE10, RAW-QUANTILE-SHAPE01 and BRIDGE-DONOR-JENSEN03. Research only; general R³ regularity OPEN. Exact analytic deductions on smooth unforced solenoidal prefixes with integrability assumed in parent lemmas; separate rational spectral checks and sampled T³ archive audit. No bibliographic novelty claim.

## 1. Hypotheses, notation and a geometric occupation bound
Keep the notation and fixed-cut filters of MOVING-RENEWAL03. E=||u||²/2, Z=||Λu||²/2, E'=-2νZ; H(k,t)=∫w dα, w=r²/(r²+k²), dα=r|û|²dξ/2, Q=kE, ell=∫w(1-w)dα/H. H>0 on the interval under study. Let A=ℳA, P=ℳP, R=ℳI−ℳd denote the integrated donor stock, signed high-block power and net renewal above k (not the full critical source). Set a0=18990617/5898240, beta=27/100. Choose a fixed h>0 satisfying h≤ν² and c_* sqrt(65h)≤ν a0 with the valid R³ Sobolev constant and c_* in RENEWAL03. For every AC k(t)>0 with H(k(t),t)≤h, the inherited upper bound is
R ≤ a0 ν [k² H (9+beta sqrt(kE)/ν)−B_H],
where B_H=∫r²w dα. Jensen gives B_H≥k²H(1/ell−1); therefore R≤0 whenever 1/ell≥10+beta sqrt(Q)/ν. Failure of this sufficient test is not a claim about the actual sign of R.

New geometric inequality: set x=r/k. Then r w(1−w)=k x³/(1+x²)². Differentiation gives max_{x≥0} x³/(1+x²)²=3sqrt(3)/16<13/40, achieved at x=sqrt(3). Hence ell H≤(13/40)Q (the sharper constant 3sqrt(3)/16 also holds). This uses ordinary E, not critical C or palinstrophy Q4. If Q≤3H/10, H≤h≤ν² implies sqrt(Q)/ν≤sqrt(.3)<11/20, and
ell[10+beta sqrt(Q)/ν] ≤ (3/10)(13/40)(10+beta(11/20))<1.
Consequently the set B_bad={t:1/ell<10+beta sqrt(Q)/ν} can occur only at Q>3H/10. Separately, w≤r/(2k) gives Z≥2kH. On B_bad:
−(E²)'=4νEZ≥8ν H Q>(12/5)ν H².
Integrating the nonnegative dissipation of E² over this measurable set gives
∫_{B_bad∩[s,t]} H² dr ≤ (5/(12ν))(E(s)²−E(t)²).
This is an a priori weighted occupation bound for this diagnostic on any such moving cut. For the actual quantile H=h on a connected C>h interval, |B_bad|≤5(E(s)²−E(t)²)/(12ν h²). More generally on any cut with H≥θh, θ>0, the measure of the bad set there is bounded by the same RHS divided by θ². It is not a bound for unweighted bad time at the running maximum when H can approach zero. On the true quantile, ∫k dt≤ΔE/(4νh) and |{k≥R0}|≤ΔE/(4νh R0) for R0>0. These bounds cannot exclude short high-k episodes or a finite blowup endpoint. The h choice can make the measure bound very large; no claim that it forces a good interval before the endpoint.

## 2. New weighted renewal expenditure and moving-stock identity
Fix E_s=E(s)>0, and m(k)=k(9+beta sqrt(k E_s)/ν). By energy monotonicity and the inherited R inequality,
R+a0νB_H ≤ a0ν kH m(k), and R_+≤a0ν kH m(k).
Since kH≤Z/2, integration yields
∫_s^t R_+/m(k) dr ≤ (a0/4)(E_s−E(t)).
This bound applies even to nonmonotone moving cuts as long as H≤h; no assumption on R sign or number of excursions. a0/4=18990617/23592960≈.804927274916. It does not imply unweighted integrability at unbounded k. In particular for any finite M>0 the unweighted positive renewal restricted to {k≤M} is bounded by m(M)(a0/4)ΔE. Thus an obstruction to controlling total positive renewal must involve unbounded scales (or failure of the stated smooth-prefix/integrability assumptions), not repeated visits to a bounded range of k.

On a monotone AC cut (e.g. running maximum of the true quantile on a connected C>h interval), the parent exact Leibniz ledger is A'=R−P−k' A_k, A_k≥0. Differentiate A/m:
P/m=R/m−(A/m)'−k'A_k/m−A (d/dt)m/m².
Here m'(k)>0, k'≥0 and A≥0, so both boundary contributions are nonpositive. Keeping the same viscous reserve already used in RENEWAL03:
∫_s^t (P+a0νB_H)/m(k) dr
≤ A(s)/m(k(s))−A(t)/m(k(t))+(a0/4)ΔE
≤ (41/4)h/m(k(s))+(a0/4)ΔE.
This is a signed weighted P integral, not ∫P_+ and not the full contrast source. B_H is retained from the same inherited inequality; it is not an independent extra dissipation. On the running maximum use actual H, not h, in all lower bounds. No reset of stock between cycles. At fixed E_s>0, m(k) grows as k^{3/2} at high k, so even these uniform bounds do not close the critical unweighted flux, P_+ excursions or the remaining J_a+J_c. No proof of control of kE or global regularity follows. Physical R³ units: Q,H,A L_phys^4/T², m L_phys^−1, R,P,νB_H L_phys^4/T³; weighted time integrals have units of E. Periodic normalized-average measurements require their own constants; do not transfer the R³ smallness thresholds.

## 3. Actually executed verification
Local Python 3 Fraction verifier check.py, seed 4404, 1000 synthetic radial measures (12 positive radii per measure) scaled so H≤ν². The stricter Sobolev h threshold is not tested by these fixtures. 5000 core exact inequalities (geometry, kH≤Z/2, Jensen, and two weighted upper-envelope tests), plus branch checks, all PASS; 602 outside, 398 inside the formal sufficient test, 372 positive upper envelopes (NOT actual PDE renewal signs), and 6 one-shell controls. Exact outside classification via squaring only nonnegative sides; root upper bounds via isqrt. Also verifies beta covers the inherited low-strain coefficient using pi>3.14159 and rational squares. This tests spectral algebra, not the nonlinear R³ premise or an NS trajectory. [check.py](../evidence/BRIDGE-OCCUPATION04/check.py) SHA256 aa5d72ab965bd3524fb8cfb751342c84bff60bb7da9229712978aa9418d6fa6f; [result.json](../evidence/BRIDGE-OCCUPATION04/result.json) SHA256 9907c65a24756d850ef69cfd5666fc6c842105003d822f7e23c6bf9cedb04932. Run python check.py.

Independent read-only replay of the actual stored CORE-AUDIT-BRIDGE11 traces 151243219061 (nu=.001) and 151243219105 (nu=.016), 13 samples each, from UNIFIED01 run 49165229304. Recomputed ell≤(3sqrt(3)/16)Q/H on all 26 samples, minimum slack 1.49814944784 and 1.17046167068 respectively; min Q/H 6.91451100828 and 5.82241882188. Formal mobility test fails all 26, but these use diagnostic H=hstar≈52.4083 in normalized T³, NOT the R³ small h (max H/nu² approx 5.24083e7 and 2.04720e5); no application of occupation or renewal theorem to those traces. This is a geometric replay only, not a new simulation. Trace blobs 26f5dfbdf14b8baae5ecd722d17bba3c86d3bcc1 and 38c9324db02e0b84433477f6860261f135923938, fetched from main. All archive numerical signs are subject to discretization and sampling.

## 4. Checkpoint
HEAD at start 08aa6b858b772867efdc5e1f722b4872af0fa5b2; parent renewal blob 662325a43265911037229017434abcf46c595318, moving donor blob 896275a3e86381beaa1cfdc4a96f8f7e8253e6e6, QUANTILE-SHAPE01 fa317d08cf4223993452973f4b1a59978ee8a4ae, DONOR-JENSEN03 f725ca4d3cfefb0bdcd649a767eb9a0bc99f9c49. Reviewed existing energy clock and geometric envelope to avoid duplicate claims. LOCAL-DONOR02 run 49164207968 last checked 5/6 SUCCESS, 256³ job 151239850411 still in progress. Both 192³ runs already completed; no new result inferred from unfinished job. No new native CORE dispatch, DNS, PDF, scheduler or proof ledger change. Choice of conservative rational coefficient, test seed and archive pair autonomous. Next: replace k^{3/2} expenditure loss by a smaller state-dependent cost with provable boundary correction, or control signed high-scale episodes using the full quantile flux and resolved J_a+J_c. General R³ OPEN.
