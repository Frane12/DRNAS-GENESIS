# NS-SAT coupled production and quadratic brake: exact initial jets

Scope: real smooth solenoidal Fourier-polynomial data on periodic Τ³ of period 2π, using spatial-average Parseval. No truncation of generated modes when computing the initial vector field and both temporal derivatives. This is a local-in-time statement for smooth NS solutions, not a DNS trajectory, a cumulative budget result or a global regularity result.

## Definitions and derivation

Use U=2E=||u||², Z=||ω||², a=−Δu, b=P(u×ω), A=||a||², P=<a,b>, H=P−νA. Then U′=−2νZ and Z′=2H. With Q=UH/(νZ²), let V=νQ=UH/Z². For each fixed viscosity,

- w=u_t=b−νa; a_t=−Δw; b_t=P(w×ω+u×curl w).
- w_t=b_t−νa_t; a_tt=−Δw_t; b_tt=P(w_t×ω+2w×curl w+u×curl w_t).
- H′=<a_t,b>+<a,b_t>−2ν<a,a_t>.
- H″=<a_tt,b>+2<a_t,b_t>+<a,b_tt>−2ν(||a_t||²+<a,a_tt>).
- V′=(U′H+UH′−2VZZ′)/Z².
- V″=(U″H+2U′H′+UH″−2V((Z′)²+ZZ″)−4V′ZZ′)/Z².

All Fourier sums are exact rational. Differentiated Lamb and independently projected advective formulas are checked at every output frequency up to and including b_tt. A further independent checker computes Q, Q′, Q″ from literal raw vectors using exact degree-4 Taylor interpolation of projected advection, not the differentiated Lamb expressions.

## Exact high-Q initial-data witness and viscosity continuum

Write u(x)=Σ u_k exp(i k·x), u_{−k}=conj u_k. Positive representatives:

| k | Re u_k | Im u_k |
|---|---|---|
| (1,1,0) | (1,-1,1) | (4,-4,1) |
| (2,0,1) | (0,-1,0) | (1,-1,-2) |
| (3,1,1) | (2,-7,1) | (0,2,-2) |

These are exactly divergence free. U=210, Z=1578, A=15642, P=498. For ν=83/260700, exact H=24651/50, Q=9033255/69169, Q′=108908705217759932/32802362444225, Q″=159027686069607909132053578/11807588409025958443125. All signs are strict. w, w_t, b_tt contain 12, 30 and 54 nonzero signed modes respectively. Independent Taylor interpolation reproduces all six H,Q derivatives through second order.

**Continuum viscosity result for this fixed field.** The coefficients below are exact in ascending powers of ν. Since w is degree 1, w_t is degree 2, b_t degree 1, b_tt degree 2 in a fixed ν, the above formulas imply H,V,V′,V″ have degrees ≤1,1,2,3. Their coefficients are reconstructed by exact Newton forward interpolation at integer viscosities and checked at unused nodes and the anchor. For all 0<ν≤1/50, the lower bounds use exact negative-coefficient dominance.

| polynomial | coefficients (low degree first) | explicit lower bound at 0<ν≤1/50 |
|---|---|---|
| H | 498; -15642 | 4629/25 |
| V | 2905/69169; -91245/69169 | 10801/691690 |
| Vprime | 1903616702/1800953253; 2453686/18191447; -77308744/18191447 | 1187847047336/1125595783125 |
| Vsecond | 682078282856/157883568513; -1676352594323632/16577774693865; -77398611412/4784350561; -182034859728/4784350561 | 118683897911495837/51805545918328125 |

Therefore H>0, Q>0, Q′>0, Q″>0 for every member of this continuum viscosity family. And Q≥(10801/691690)/ν→∞ as ν→0. This rules out a universal viscosity-independent instantaneous threshold above which Q cannot be growing and convex. It does not show that one fixed-viscosity trajectory has unbounded Q, a viscosity-uniform interval of positive growth, or nonintegrable J. No inference to arbitrary fixed ν and fixed R³ energy is made here.

## Exact finite CNF panel

Four distinct connected fields (three triads including a previous witness used as negative control, and one 6-representative 3D support), each with ν/(P/A)∈{10⁻⁴,.01,.5,1.1}. This is a 16-field-viscosity table selected after an exploratory floating search (200 draws, 69 candidate parameter pairs; NOT a blind test). Each query additionally requires strict H>0, Q′>0 and nonnegative Q″.

| Q minimum | satisfying exact cases | table result |
|---:|---:|---|
| 0 | 7 | SAT |
| 1 | 7 | SAT |
| 10 | 6 | SAT |
| 100 | 6 | SAT |
| 1000 | 3 | SAT |
| 10000 | 3 | SAT |
| 100000 | 0 | UNSAT |

Best Q in this finite panel is 912358755/69169≈13190.28 at ν=83/26070000. For Q≥100000, the finite table is UNSAT. This is **not** an UNSAT over arbitrary parameters and is not a universal bound: the exact continuum family above can exceed any fixed threshold by reducing ν.

The CNFs use four bits selecting one of the 16 field-viscosity pairs, one blocking clause per invalid index. The exact rational verifier independently audits each Boolean assignment and constructs a checked RUP refutation when all indices are blocked. SAT models are checked directly. No CDCL is used in this logic or arithmetic. Native DRNAS CORE 0.1.2 replay also completed, verified independently below.

## Reproduction

From this directory (the prior `optimal_recharge.py` is reused):
```sh
python3 quadratic_interval.py
python3 check_quadratic_jet.py
python3 quadratic_panel.py
```
`quadratic_interval.json`, `quadratic_independent.json`, `quadratic_panel.json` contain exact outputs. `quadratic_jet.py` is the complete full-frequency rational derivative verifier.

## Native DRNAS CORE replay

Native `Frane12/DRNAS-SAT` CORE 0.1.2 compiled from commit `012315d0a62443667aad69fe0dd42c72dd375630` using its canonical `core/build.sh`, then all seven exact table CNFs replayed through `core/run.py` with 5 s solve and audit budgets. `core/verify.py` was subsequently rerun as an independent audit on all seven native certificates. All **7/7** conformed to expected statuses, with six SAT models from `constant_model` and one UNSAT certificate from `structural_GF2`. No CDCL fallback. Native certificates, SHA-256 digests, solver telemetry and audit status stored under `quadratic_native/`. This verifies the table encoding and native evidence (not a solver performance or general PDE certificate).
