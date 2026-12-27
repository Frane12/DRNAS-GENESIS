# Actual P4 sharp negative H^-1 complement: exact rational post-audit

Scope: actual periodic NS prefix [0,1/100] of original P4 history, 100 slabs with original H1/H2/H3 error; inherited scalar projection artifact 17974741664 SHA256 0047e0a93f394c1203eb3048b22bd0a79dde472b47b3d63ae2e1214d4dd94d65. No propagation, no reset, no extra JE/A or 3/4 D3 debit, no R³ conclusion.

## Actual fixed-eta Gram response

With eta=d0*c*Vminus1, delta=Ctilde-chi-K, zeta=d0*V, actual reaction R=(4+K+delta)eta+zeta+delta²/2. Covariance delta²<=2(K-1)eta; evaluate saturation only on strictly positive denominator. For actual Gram budget L=eta+Ctilde²/2=d0*c*||L^(-1/2)q||², fixed eta implies delta in intersection
[-sqrt(2(K-1)eta),sqrt(2(K-1)eta)] ∩ [-sqrt(2(L-eta))-chi-K,sqrt(2(L-eta))-chi-K].
The convex quadratic in delta has minimizer projection of -eta onto this interval. This is a lower bound over a relaxation, not assertion that another field realizes that bound, nor a uniform a priori bound on L. When computing L-eta, retain Ctilde²/2 exactly. The threshold comparison uses signed margin (2K+3)²-2(K-1)eta, avoiding division at K=1. All interval endpoints computed with exact fractions and outward rational square-root bounds.

Exact t0 values (fractions):
- eta: 6747921875/150152 (preview 44940.60601923384)
- delta: -244000/18769 (preview -13.000159838030795)
- zeta: 42842774390625/352275361 (preview 121617.28901223098)
- K: 21681/18769 (preview 1.1551494485587936)
- chi: 770319/18769 (preview 41.04209068144281)
- Ctilde: 4000/137 (preview 29.197080291970803)
- gram_budget: 6811921875/150152 (preview 45366.840768021735)
- covariance_budget: 4912487125000/352275361 (preview 13945.020483564276)
- covariance_saturation: 476288/39299897 (preview 0.012119319294908075)
- threshold: 9933909561/109310656 (preview 90.87777829272198)
- threshold_margin: -4902553215439/352275361 (preview -13916.821209187548)
- actual_reaction: -650603921515625/2818202888 (preview -230857.73003991932)

Fixed eta minimizer delta in [−71.39432042197241,−71.3943204219724] and optimized reaction [−2852662.6222503628,−2852662.6222503623] (previews). Actual reaction is strictly adverse, even though saturation is only about 0.01212. First slab actual reaction is rigorously negative with rational bounds whose previews are [−234786.09555603,−228325.69042990], threshold [90.8403790,90.9029487], eta [44933.9116045,44950.1119459], saturation [.0120104495,.0122837403].

## 100 actual slabs

- eta: {"positive":89,"negative":0,"zero":0,"undecided":11}
- delta: {"positive":0,"negative":24,"zero":0,"undecided":76}
- threshold_margin: {"positive":0,"negative":89,"zero":0,"undecided":11}
- actual_reaction: {"positive":0,"negative":15,"zero":0,"undecided":85}
- fixed_eta_min_reaction: {"positive":0,"negative":56,"zero":0,"undecided":44}
- strict_favorable_threshold: 0
- strict_outside_threshold: 89
- certified_saturation_rows: 89

All endpoint classifications strict. Unresolved intervals are not classified as adverse or favorable. Negative optimized lower direction is not proof of actual negative reaction. Actual 15 negative slabs independently demonstrate finite-prefix adverse reaction; no cumulative uniform bound.

Code: p4_sharp_hminus1_complement_2177.py. Workflow [52107344231](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52107344231), exact row artifact 17975810538 SHA256 c150f25a0db0e417599c98802a30a63c715e520b4e47649e79f9393f68f9a07a.
