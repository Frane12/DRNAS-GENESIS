# Genuinely unseen material polynomial comparison: complete actual outcomes
Run 51932952991 all13 workflow jobs SUCCESS, freeze artifact 205262e5a21470af8cef81e1383b1a96d313fdc583f4f6979a912df4eae882cb, frozen before all trajectory integration. Full raw emitted MJ_TRACE/MJ_DONE retained. Four new seeds, six/5/5 event-types predicted by linear/quadratic/cubic; six/7/7 abstentions. Evaluate each event type once using strongest N64 half lane supplemented by independent controls, not count multiple numerical lanes as new forecasts.
| Degree | hit (contained bracket) | elapsed-window miss | unresolved before upper bound | abstentions | mean absolute root error among same three observed events |
|---|---:|---:|---:|---:|---:|
|1|3|3|0|6|.0307291191|
|2|3|2|0|7|.0062973512|
|3|3|0|2|7|.0046588412|
Cubic reduces timing error ~6.6× vs linear on the same three actual event occurrences; quadratic reduces ~4.9×. This is a finite blind numerical panel, not universal prediction. Cubic has no elapsed-window miss **among three resolved predictions**, two remaining predicted windows censored, seven abstentions; do not call perfect. All abstentions had no sampled event within accepted prefix, not counted as hits.
|Actual event|frozen linear root|quadratic|cubic|actual N64 half linear interpolation|sample bracket|
|---|---:|---:|---:|---:|---|
|MJ01 self −→+|.3195857984|.2474191693|.2352801755|.2408032020|[.24,.25]|
|MJ03 pressure −→+|.2314161605|.2419573262|.2346965931|.2390811595|[.23,.24]|
|MJ04 self +→−|.1465707132|.1429105555|.1563794058|.1523104752|[.15,.16]|
All three inside all provably frozen *heuristic* windows, no interval theorem. The cubic is not always closer than quadratic (MJ03 pressure); report per event. MJ02 pressure linear and quadratic forecast windows elapsed without sampled crossing; cubic abstained. MJ02 self quadratic window elapsed by .441, cubic window ends .54445 not reached. MJ03 self and viscosity linear forecasts missed elapsed windows on accepted full .6; higher degrees abstained. MJ04 cubic-only pressure forecast ends .4982936, accepted .496, unresolved not miss or hit.
## Controls
N64 primary actual .001 until CFL switches .420/.397/.437/.431 for MJ01/02/03/04 respectively; N64 half .0005 throughout, so all three event brackets genuinely independent. Spatial N48 .0005 all retained. Max shared N64 diagnostic temporal scaled discrepancy <=1.87e−11, event interpolation difference <=2.14e−13. Spatial event time interpolation difference max <=1.01e−5, same sampled sign bracket. Spatial paired samples max scaled grad derivative discrepancy .004691, no continuum certification.
| seed | N64 accepted | N48 accepted |
|---|---:|---:|
| blind-MJ-03 | 0.6000000000000003 | 0.4345000000000002 |
| blind-MJ-02 | 0.4410000000000002 | 0.33200000000000013 |
| blind-MJ-01 | 0.48250000000000026 | 0.38050000000000017 |
| blind-MJ-04 | 0.4960000000000003 | 0.3940000000000002 |
Only MJ03 N64 both lanes reach .6, others capacity gates, all N48 capacity stops. No reset or forecast refit. Finite accepted-prefix numerical dynamics, no uniform nonlinear remainder or future sign guarantee. No D3 debit.
