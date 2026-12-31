# DRNAS — egzaktni first-passage sat, bez zasebnog člana povratne normalizacije
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to [DONOR-RECEIVER](COMMON_DONOR_RECEIVER_MOVING_WINDOW_SIGNED_LEDGER.md). The new causal clock removes the standalone signed off-front normalization term by an exact change of variable, but never discards real signed nonlinear work. It also isolates the only active component whose work is not already exactly balanced at a given endpoint. No new spatial cutoff assumption, no ¾D₃.

## 1. Same full history and exact cancellation
Use the original smooth unforced nonzero R³ NS prefix from time a, E=||u||₂²/2, Z=||ω||₂²/2, α=Z′/(2Z), H=α/Z, n=ω/√(2Z), λ=||∇n||₂², σ=〈n,Sn〉, μ=σ+νλ, B=μ/Z. The exact DOUBLE-STRETCH identity before ANY spectral upper estimates is
    (log B)' = R_exact/μ − 3α,     B>0,
    R_exact = Q_p+||b||²−2ν C₀−ν²||Δn||²−ν²||d||².
Here b=(S−σ)n, d=Δn+λn and Q_p,C₀ are the original full pressure and commutator. Let Z_R(t)=max_(a≤s≤t) Z(s) and ρ(t)=log(Z_R(t)/Z(a)). Both depend only on original past and present. The advancing first-passage set F is {Z=Z_R, Z′>0}; a.e. ρ′=2α 1_F. No definition of F depends on a filtered trajectory.

Set
    A=μ√Z/Z_R^(3/2)=B (Z/Z_R)^(3/2).
On A>0 the exact identity gives
    (log A)' = R_exact/μ − (3/2)ρ'.                      (1)
Indeed (log A)'=(log B)'+3α−(3/2)ρ'. For B(Z/Z_R)^s the ordinary α coefficient is 2s−3; s=3/2 is unique within this simple family that cancels it. A preserves the units of B. At every first-passage state Z=Z_R, A=B≥H. During a drop A is reduced relative to positive B by the actual Z/Z_R ratio, not by an imposed braking term. This is a normalization identity, not a claim that the real pressure or return work vanishes.

## 2. Clipped record law on arbitrary prefixes
Choose h₀>0 with h₀≥B(a); set J={B>h₀}, J_R={A>h₀}, L_B=log(max(h₀,B)/h₀), L_R=log(max(h₀,A)/h₀), both initially zero. Since Z≤Z_R, J_R⊂J. At each active time μ>h₀ Z_R^(3/2)/√Z>0. At Z=Z_R the two masks and clipped logs coincide. Locally on a smooth nonzero finite prefix, Z_R, A, L_R are absolutely continuous (running maximum of a smooth Z, positive Z_R); the Lipschitz clipping chain rule makes (1) valid in integrated form without dividing at zero or creating a contribution on the threshold level. Hence
    L_R(t)=∫_(J_R∩[a,t]) R_exact/μ ds − (3/2)ρ(t)+(3/2)ℓ_R(t),
    ℓ_R(t)=∫_(F∩J_R^c∩[a,t]) dρ.                       (2)
On F, H>0 and ν/H dρ=2νZ dt exactly. On F∩J_R^c, A=B≤h₀, H≤A. Thus
    ℓ_R(t) ≤ h₀ E(a)/ν,
    ∫_(F∩[a,t]) exp(−L_R) dρ ≤ h₀ E(a)/ν.             (3)
For the second inequality H≤A≤h₀ exp(L_R) throughout F. Ordinary kinetic energy E′=−2νZ is the only integral budget in (3). No future lower energy floor.

## 3. Exact audit of omitted intervals, and active-component bookkeeping
The exact B identity was
    L_B(t)=∫_(J∩[a,t]) R_exact/μ ds −3∫_(J∩[a,t]) α ds.
Subtract (2) at any t with Z(t)=Z_R(t), including every true first-hit record endpoint. Since L_B=L_R there and J_R=J on F, ρ′=2α1_F gives
    ∫_((J\J_R)∩[a,t]) R_exact/μ ds
       = 3∫_((J\F)∩[a,t]) α ds.                       (4)
Thus the exact signed work on the dropped mask cancels exactly the standalone off-front normalization term from the shared start to the common endpoint. Neither integral separately has to vanish. This equality is NOT true with an estimated numerator substituted for R_exact.

There is a useful stronger bookkeeping reduction. J_R is open relative to the prefix. For any one connected active component (s,e) completed before t, with A=h₀ at its finite endpoints, L_R=0 there. Equation (1) integrated on it gives
    ∫_s^e R_exact/μ ds = (3/2)(ρ(e)−ρ(s)).              (5)
This also holds for a component starting at a if its clipped initial value is zero (by our h₀ choice). In particular a completed active excursion that gains NO new log-record level has zero NET signed normalized work. Its internal positive and negative work may be arbitrarily nonzero. This is why the exact signed history must be integrated, not the positive part. Countably many completed components may be summed on any compact smooth prefix: Rexact/μ is bounded on J_R there because μ≥h₀ Z_R^(3/2)/√Z and the full quantities are smooth, Z positive; ρ is absolutely continuous. Therefore there is no conditional rearrangement of a divergent series.

For t∈J_R, let s(t) be the left endpoint of the current active component (or a). All completed components can be booked by (5) EXACTLY, not via a possibly loose upper estimate. The residual clipped storage is simply
    L_R(t)=∫_(s(t),t) R_exact/μ ds
                     −(3/2)(ρ(t)−ρ(s(t))).             (6)
For t∉J_R, L_R(t)=0. One need only control the signed work above geometric advance on the STILL ACTIVE component, including all its dips, zeros of Z′ and returns. This does not claim that every short excursion terminates, that active components have bounded length, or that different time histories have the same endpoints. On a component with new record advance, (5) does not say zero work.

## 4. Same spatial window, one time integral, no extra return debit
The proved DONOR-RECEIVER upper bound on J has full radial subtraction, explicit remaining 1/8 curvature coefficient and all d², plus paid low/mixed and other finite ordinary-energy terms. In particular it provides R_exact/μ ≤ R_window/μ + R_paid(t) on J, with ∫_J R_paid dt≤C_data(T), R_paid≥0 chosen as the prior upper bounds. It applies without change on J_R⊂J. Putting W_R(t)=∫_(J_R∩[a,t]) R_window/μ ds yields
    L_R(t) ≤ W_R(t)−(3/2)ρ(t)+C_data(T).                (7)
There is now NO standalone ±α return integral to estimate; genuine signed return work remains in R_window on J_R. The old finite-budget spatial estimates are used once, not repeated in a second clock. The active set changes, so there is no claim that W_R is numerically smaller than the old W_net,window for every history.

Alternatively, using (6), one may estimate only the current active component:
    L_R(t) ≤ ∫_(s(t),t) R_window/μ ds
                  −(3/2)(ρ(t)−ρ(s(t)))+C_data(s(t),t), (8)
where C_data(s,t)=∫_(J_R∩(s,t)) R_paid, bounded uniformly up to a hypothetical finite T*. The error cost of already completed components need not be added if their exact net (5) is known. When s(t)→T*, the cost of the old nonnegative integrable paid bounds on that terminal subinterval tends to zero. This last assertion uses proven integrability on the finite history, not cancellation of the unproved remainder. Formula (8) may be more convenient if returns repeatedly cause the record-normalized threshold to be crossed; if one terminal component never exits, the original cumulative task remains.

## 5. Precise remaining harmonic-log decision
From (3) and (7), on hypothetical infinite first-passage growth to a finite T*, it would suffice to prove
    W_R(t) ≤ (3/2)ρ(t)+log[(2+ρ(t)) log(2+ρ(t))]+C_data
at first-passage times forming a level set of divergent ∫dρ/[(2+ρ)log(2+ρ)]. That would contradict (3). Equivalently a bound of the same logarithmic order on the excess in (8) suffices. **Both upper bounds remain OPEN.** Conversely for each fixed C, the weighted measure of first-passage levels where the proposed whole-integral bound holds is necessarily finite on such a singular candidate; this is immediate from (3) and (7), not a new exclusion of any class.

The entire remaining 28 formal recurrence groups share this one signed common window and active-component target, no repeated class work. All same-history nonlinear coefficients, pressure, deformation, commutator and retained squares are as in DONOR-RECEIVER. The time normalization alone does not force any physical sign, exclude the remaining intermediate interactions, or establish regularity.

## 6. Audit / reproducibility
Independent audit: unique exponent 3/2, a.e. clipping chain rule and first-passage derivative, exact skipped-level price, exact mask equality at true record endpoints and completed-component balance (5). For NEMESIS, on accepted same-history fields compare A,B, masks, true Z_R, and exact R_exact/μ from the unfiltered original formula. Check (2),(4),(5) with signed integrals and boundary/temporal resolution before reporting any upper-estimate W_R. Preserve exact ties and returns; do not treat a sampled crossing as rigorously continuous without a certified temporal bound. No numerical certification is claimed here. ¾D₃ netaknuto.
