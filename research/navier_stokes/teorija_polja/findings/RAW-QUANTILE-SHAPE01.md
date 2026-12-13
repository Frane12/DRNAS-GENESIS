# RAW-QUANTILE-SHAPE01 — sharp shape–mobility envelope and UNIFIED01 archive audit
13.12.2026. Analytic extension of BRIDGE09/10, RAW-GEOMETRY-QUANTILE-COMPOSITION01 and RAW-LEAK-CLOCK-COMPOSITION01. Exact spectral geometry on smooth prefixes; numerical archive checks are sampled periodic Galerkin only. R³ OPEN. No bibliographic novelty claim.

## 1. Exact shape–mobility envelope
E=||u||²/2, C=||Λ^(1/2)u||²/2, Q=KE, H=∫w dα=h on C>h>0, w=r²/(r²+K²), dα=r|û|²dξ/2, L=2∫w(1−w)dα. Fix a time with E,K>0. Let dμ=|û|²dξ/(2E), x=r/K, a=2x/(1+x²), b=(x²−1)/(1+x²). Then a²+b²=1, a∈[0,1], θ=2(C−h)/Q=∫a dμ, m2=∫a² dμ, ℓq=L/Q=∫a(1+b)/2 dμ. Do not confuse ℓq with BRIDGE10 ell=L/(2h).
For θ>0, dπ=a dμ/θ is a probability measure; Jensen gives (∫b dπ)²+(∫a dπ)²≤∫(a²+b²)dπ=1. Hence
(2ℓq−θ)²≤θ²−m2²≤θ²(1−θ²),
since m2≥θ². Thus
θ(1−sqrt(1−θ²))/2 ≤ L/Q ≤ θ(1+sqrt(1−θ²))/2.
A convenient weaker lower bound is L/Q≥θ³/4. The stronger lower envelope can be evaluated stably as θ³/[2(1+sqrt(1−θ²))]. The envelopes are sharp for fixed θ: single-radius spectra x≤1 or x≥1 respectively; on R³ approximate by thin solenoidal Schwartz annuli. At θ=1 L/Q=1/2. For θ→0 a one-shell x→0 has L/Q~θ³/4, ruling out uniform positive mobility from energy alone. The result is kinematic, not a new conserved quantity. E normalized physically on R³ or by spatial mean on T³; Q,C,L have the same units, θ,m2,ℓq dimensionless. H=h may be replaced by the actually evaluated H for algebraic checks.

## 2. Coupling to the signed clock
On C>h, (log Q)'=(P_H−2νB_H)/L−2νZ/E. If θ≥θ0>0 throughout an interval, the lower envelope gives L≥Q g(θ0), g(s)=s(1−sqrt(1−s²))/2 increasing. Thus the positive quantile velocity is bounded by (P_H−2νB_H)_+/(Q g(θ0)); do not divide a negative numerator by a lower bound and call it an upper bound. Using BRIDGE10 |P_H|≤C_S Z sqrt(B_H) (C_S denotes that combined Sobolev constant), square completion gives
(log Q)'≤ C_S² Z²/[8ν Q g(θ)]−2νZ/E.
This is conditional on the evolving fields, not an apriori regularity estimate. It identifies loss of spectral shape control and positive signed renewal as distinct obstructions. If θ decreases to zero there is no uniform lower bound from this lemma. No transfer of the periodical numerical constants to R³. Retain the distinct RAW fixed-cut donor and sharp enstrophy ledgers; no double-spending viscous reserve.

## 3. Actual archive replay, no duplicate DNS
Run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49165229304 : smoke + eight DNS jobs SUCCESS, source unified.py at ba5b9a92c7c3a773f7d5e9f43bb12393b40ada38, workflow at f497d53f1cfc2d3a0b051a40e57570b049316b5c. Downloaded all eight DNS artifact ZIPs; SHA256 matched GitHub digest 8/8 and CRC 8/8. Replayed 144 time samples and 686 cut-time samples; no envelope violations (minimum margin .0012342419830456974 in dimensionless L/Q). Eight final Fourier fields independently reconstructed E,C,H,L with max absolute discrepancy 2.842170943040401e−14; the stronger second-moment inequality also passed all eight. These are floating-point diagnostics, not interval estimates or independent PDE integrations. 1000 additional exact rational spectral mixtures tested the squared inequalities. No new DNS or native dispatch.

|archive|artifact ID|theta min|max|L/Q min|max|
|---|---:|---:|---:|---:|---:|
|reverse96|16697593730|.683579934|.739461560|.141862934|.170249101|
|reverse64|16698055424|.683613660|.739461560|.141887058|.170249101|
|reverse64fine|16697562580|.683613659|.739461560|.141887058|.170249101|
|reverse48|16697796016|.684063800|.739461561|.142186187|.170249102|
|holdout64|16697414439|.680173777|.734070535|.141083020|.168573945|
|shear64|16697373204|.857102606|.892009657|.213813721|.247465643|
|shear48|16696584478|.857102606|.892009519|.213813721|.247465572|
|shear64low|16697881490|.857102606|.864030772|.213813721|.216184159|

UNIFIED01 reverse 64³ dt=.0025→.00125: max palinstrophy Q (workflow name, NOT adaptive KE) 2417.6478349→2417.6479018, relative difference ~2.77e−8; spatial 64³→96³ at dt=.0025 gives 2440.9173143 (+.9625%). At 96³ max edge palinstrophy fraction .01391024 still fails .001 screen; all five random runs fail tail screen. Shear runs pass tail screen, not proof of continuum convergence. Significant negative RAW reserve samples D<−1e−10: 7/686, all shear64low at K2, min D=−11.0290234375; distinguish roundoff around −7.54e−17. On the other hand projected sufficient test passes only 1/13 for each ν=.016 shear run, not 13/13. The full fixed-cut identities from traces have max absolute defects RAW 3.19744e−14, donor 1.66220e−14, feedback 1.73941e−11, tensor 1.06581e−14. No claim that all hypotheses pass because CI succeeded.

## 4. Reproduction and checkpoint
For downloaded artifact ZIPs use trace.json, summary.json, final_field.npz. Recompute θ=2(C−H)/(KE), ℓq=mobility/(KE); check squared inequality. Final field u is forward-normalized rFFT, with weights 2 on interior last-axis modes and 1 at endpoints, e_k=weight*sum(abs(u_k)^2)/2, r from fftfreq/rfftfreq on [0,2π]³; compute θ=sum(e*a)/sum(e), m2=sum(e*a²)/sum(e), ℓq=sum(e*a*(1+b)/2)/sum(e). Exact rational regression:
```python
from fractions import Fraction as F
import random
rng=random.Random(4139)
for j in range(1000):
    x=[F(rng.randint(1,100),rng.randint(1,100)) for _ in range(1+j%9)]
    p=[rng.randint(1,50) for _ in x]; p=[F(v,sum(p)) for v in p]
    a=[2*v/(1+v*v) for v in x]; b=[(v*v-1)/(1+v*v) for v in x]
    assert all(v*v+w*w==1 for v,w in zip(a,b))
    th=sum(w*v for w,v in zip(p,a)); m=sum(w*v*v for w,v in zip(p,a))
    l=sum(w*v*(1+y)/2 for w,v,y in zip(p,a,b))
    assert (2*l-th)**2<=th*th-m*m<=th*th*(1-th*th)
```
Local full archive audit.py SHA256 9a858064b41c727c55425475260f7b1c71e06c5b7a0e9142fb40990f922ce0c8; result.json SHA256 8cb36ace0d6323199cbd875f73200c99e8ef9645438f1a34ba2c186f5f58ed33. No claim binary artifacts added to main. Checkpoint start 04f44498854e9f18104b54ea4255629753e500c3; before write 276b601960b9242d0c7fac918d4ddf22e465f055 (RAW-LEAK-CLOCK-SWEEP02 code), inspected latter to avoid duplication. 30 recent runs and 25 open PRs reviewed by metadata; LOCAL-DONOR02 run 49164207968 at 3/6 completed, preserve remaining three jobs. BRIDGE07, LOCAL-DONOR01, CONCENTRATION02, BRIDGE05 completed successfully; their complete data not independently audited here. Branch protection read 403; ordinary non-force write only, preserve unrelated changes. No change of scheduler or proof ledger, no new PDE prefixes; missing RESTART38 frozen references and R³ EXIT chain still block certificate promotion. Next: use envelope and second moment on SWEEP02 and UNIFIED trajectories, target low-theta events and actual signed flux; evaluate higher-resolution donor archive when complete.