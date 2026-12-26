# DRNAS overnight YOYO / signed high-frequency budget — 22–23 December 2026

**Status:** exact partial cumulative continuum estimates for the existing clipped K-only route on smooth strong, unforced R³ solutions (standard H⁵/rapid-decay data for reference smoothing); global regularity still open. One consolidated local evidence package, following Frane's overnight instruction. Base PR #519, head 65d11d504342fb3a3704adde6417ae69a90b0ed8, stacked on #518. No remote commit during sleep. No redundant DNS. All mathematical derivations independently reviewed by NEMESIS; symbolic/algebra controls are consistency tests, not proofs by finite enumeration.

## Read in this order; do not sum overlapping ledgers

1. Existing remote PR519: all low-containing gradients and previously closed pressure/turn, initial weighted D/B clocks; MIXED_BAND_DEBIT_ANALYTIC.md records partial proof context.
2. YOYO-DELAYED-HISTORY.md: adaptive heat-old-history exact decomposition, shifted energy clock, fixed-lag pressure/turn proof. Later affine reference REPLACES heat-only reference, preserving relevant clocks.
3. YOYO-LOW-TRANSPORT-RESPONSE.md and YOYO-HIGH-OUTPUT-WEDGE.md: true affine low-input transport and high-output pressure null/tail wedge, expanded output cap.
4. YOYO-HH-SOURCE-WEDGES.md: exact remote/asymmetric/safe-shell direct-forcing removal, unsafe weighted occupation. The reference now includes these operators.
5. YOYO-ANGULAR-NULL-RESPONSE.md: exact all-ratio angular null pressure, angular and low-output advection reference. All direct-source masks disjoint, this is latest reference; small parameters recalibrate the same ledger, not extra costs from older variants.
6. YOYO-SHELL-REACTIVATION-CLOCK.md: actual shell recurrence bounds (independent side result, not a proof of the K residual). Finite weighted transfer/variation; fixed-shell reactivation restriction and all-shell record-weighted count. Costs can decrease with scale.
7. YOYO-HIGH-PRESSURE-CROSS.md: exact IBP against full ω in surviving pressure mask, pressure-gradient clock, paid historical Δu cross and recovered rotation reserve from full Poisson WITH explicit correction of already paid masked sources. This replaces original high Hessian residual; do not keep both. Full material acceleration/particle increment clock is separate.
8. YOYO-ROTATION-CONCENTRATION-TRANSFER.md: actual physical fourth moment yields extra magnitude/direction dissipation, all phases, pays residual historical-strain² coefficients and pure historical strain triple in remaining pressure/viscous gradient tensors. Its final entire-vector U supersedes earlier longitudinal-only U. Its β and Young allocation are superseded by final sharp history note.
9. YOYO-SHARP-HISTORY-MIXED.md: final current exponent 35/16 from Nash and exact all-phase clocks, further mixed fixed/adaptive-history coefficients paid; exact compact-solenoidal local adverse jet explains insufficiency of instantaneous geometric reserves alone. This is the latest combined stock ledger.

## Final current budget

E=||u||²/2, Z=||ω||²/2, D=||∇ω||², M=sup Z, A=M^-4/3 Z^-2/3, τ'=Z, exact ∫Z≤C_E, ∫AD≤C_D. K=(W3/2)^1/3 M^-4/3, a=α₊, W_j=∫r²a^j, r=|ω|, Kδ=max(K,δ). Extra physical concentration stock L=κ M^(-35/16) sqrt(∫r⁴). Joined Y=Kδ+L:
dY/dt + record action Z j_rec/128 + retained nonnegative physical losses ≤ B_paid(t)+R_open(t)+g(t)Y,
with ∫B_paid, ∫g finite uniformly before any possible first singularity by the proved clocks. Here j_rec is F₊² at advancing records in internal time (physical rate is multiplied by Z), and this shorthand must be read with the exact dτ/Z factors in the proofs. Retain active W4/(64 K²M⁴), Rrot/(16 K²M⁴), half original gradient-of-a loss; all phases κν/2 M^-β X +3κν/2 M^-β Y_dir. The integrating factor e^-∫g bounded away from zero preserves an upper signed-prefix cap if later proved. No absolute J₊ or uniform record bound follows until R_open controlled.

Remaining concrete terms: reflection gradient-pressure term; H², BN, HN, N² coefficients in recent high pressure Δu cross and all-recent Q_c tensor; pure adaptive-history cube and any actual-new strain coefficients in T_c; pure recent strain square and remaining turning. Actual nonlinear direct source complement of all removed families remains unbounded in the required strong norm. No finite universal cumulative cap on these combined signed residuals yet. The local negative control is not a full-NS singular solution; the shell cost sequences likewise only show insufficiency of established necessary costs. Physics-first next step must target actual same-flow cumulative compensation, not rename these open bounds.

## Numerical evidence (separate)

handover-audit/ contains original matched HANDOVER29 independent replay/all-resolutions report and JSON. GitHub run 51148077814 succeeded 5/5. From matched 64³→96³: J₊ 0.0240017890→0.0239824009 (−0.0808%), Z(3) +0.0825%, max spectral tail 3.04465%→0.39709%; compensation 98.8391%→98.8312%; 64³ time-halving J₊ relative shift −0.0000091%. Small extra wave on finer mesh, local sign discrepancies still present, final growth wave open at T=3. Finite DNS convergence is not a continuum certificate.

## Reproducibility

Each check_yoyo_*.py is a standalone symbolic/algebra identity, exact exponent/Young/Schur scaling or finite control script. See paired *_checks.txt (historical filename yoyo_exact_checks.txt). Counts do NOT denote 173 independent PDE theorems; no extrapolation of finite checks to continuum. No new DNS or Git Actions triggered overnight.
