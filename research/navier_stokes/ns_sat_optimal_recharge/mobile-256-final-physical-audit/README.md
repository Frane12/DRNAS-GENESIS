# Mobile 256³ final physical audit — original archived data, not a DNS rerun
24 December 2026. **Independent CSV replay and signed physical-source accounting; continuum trajectory confirmation remains open.**
Source: user archive DRNAS-1797715365441-256x3-1797716010342.zip (Library 232296736 bytes), external companion CSV DRNAS-1797715365441-256x3.csv. The external CSV has 1714 records (k=0..1713); embedded history is an exact byte prefix through k=1710, 1711 records. Use that prefix for this audit. The sole full field in the ZIP is k=1710, t=12.328992221408987. Peak k1189 has only a local 17³ patch, not a complete peak field. Agent independently verifies full endpoint and local patches in companion spatial archive. Source is a periodic MAC staggered grid, FP32 export; not R³ or a certified continuum solution.

## Reproduce the actual C
Mobile Z_mobile=½⟨|omega|²⟩; convert to Z=2 Z_mobile, E=E_mobile, H=P_mac−D=Y. For advancing sampled records, F=H/(8 Z_mobile²), J_r=∫ F d log M. Interpolate the first crossing of a previous sampled maximum within each monotone segment; trapezoid in record-log measure. Independent alternatives integrate H_+²/(8 Z_mobile³) in crossing-restricted time or use piecewise-linear record envelope M with finite difference. These are sample/quadrature reconstructions, not proof no maxima occur between outputs.
- C peak 0.03744250271196537 at t3.09100959008, Z ratio2.44113069867, H=.44798940618, H′=.28236634579.
- Z peak 15.37550499178 at t8.500757927929422; C=.014922235073295924, decrease60.14626696%; J_r=.12636242368362555.
- Full stage-history J_+ via trapezoid .12636450151571013; record fraction .999983556837. The time-quadrature and record-envelope finite-difference alternatives give final C=.01492232096 / .01492227000. E loss to peak .03922896115 (31.383% E0). Max sampled relative integrated energy balance ~5.37e−6.
- After Z peak the sampled record maximum stays fixed through the saved endpoint; C remains constant by definition. It does NOT decrease on nonrecord time.

## Separate mathematical normalization from genuine signed dynamics
C after its maximum falls while J_r rises 1.87858× and its denominator rises 4.71368×. H reaches a later sampled maximum 1.69959241 at t7.67670645, 3.79× larger than at the C maximum. Thus early C decrease is not proof of H or H′ negative. F decreases from .0668308262 to .00002324664, while C criterion F−2LC becomes negative (conditional on actual advancing records); peak dC/dL≈−.00962853. The measured pressure contribution switches from positive to negative in sampled bracket [4.38577372,4.39198075]; Ydot has a first temporary negative crossing [4.58040149,4.58637991] and subsequent changes. No precise continuous crossing inferred.
At peak, the logged pressure is −24.78989857 and net viscosity −13.93449018, strain +41.14626145. Their sum minus Ddot=.49402098 is +1.92785171. Actual logged Ydot=−2.60347063 because R_center=−4.0441636964 and R_mac=−.4871586467 must ALSO be included. R_center is discrepancy of centered production derivative versus displayed continuum-form terms; R_mac differentiates MAC minus centered production. This is not a physical negative reserve. Pressure and viscosity are genuine signed diagnostic terms but cannot by themselves be used to certify H′ negative at the peak. Even the endpoint native discrete reconstruction does not prove continuum convergence or original trajectory time-step error.

## Forward record-kernel signed accounting
Apply the exact causal kernel K_t(s)=(1−exp(−2[L(t)−L(s)]))/2 from PHYSICAL-RECORD-CAUSAL-KERNEL.md to ALL time samples, including plateaus (initial A0=0). Discrete source uses 1_{Y>0}Ydot/(8 M_mobile²), retaining all displayed signed components and separating R_center and R_mac. A second independent estimate uses secant changes of Y_+ and same kernel. At Z peak:
    strain +.3216984660
    pressure −.0676482564
    viscosity −.0696147269
    −Ddot −.0426586942
    R_center −.0188771436
    R_mac +.0035643434
    total .1264639883 (displayed Ydot kernel quadrature)
The sum equals the independently weighted logged Ydot to floating round-off. Record-log J_r=.1263624237, difference ~.00010156 (~.08%); secant kernel .1263632727, difference ~8.49e−7. No claim exact continuum integration. Pressure, viscosity and −Ddot together offset ~55.93% of weighted strain; signed numerical discrepancy offsets ~4.76% more. On the SAME data, accounting for the five displayed physical terms without the two residuals gives normalized source .037630834 at C maximum and .016742529 at Z peak (−55.51%). This is a diagnostic exclusion in a signed sum, NOT a valid rerun with residual removed. It provides genuine physical evidence of reduced normalized forcing even with discrepancy separately reported, not proof of a universal brake.
The time kernel is causal and cannot subtract already accumulated J_r after the last record. For this trajectory peak and endpoint causal sums are identical because no new sampled record occurs. Full spatial audit and temporal refinement limits must accompany any scientific presentation.

## Reproduction
Run python replay.py reduced-accepted-history.csv or give the original exact CSV filename. The reduced history preserves raw scalar diagnostics of the 1711 states (not spatial arrays). All independent quadratures and milestone results are archived. No CDCL relevance. No extrapolation across resolution or singular time. Global regularity remains open: the same-flow cumulative signed source has not yet been bounded for all smooth R³ initial data.
