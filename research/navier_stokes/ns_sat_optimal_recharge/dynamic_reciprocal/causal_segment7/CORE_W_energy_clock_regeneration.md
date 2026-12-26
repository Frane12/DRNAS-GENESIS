# CORE W energy-clock regeneration and exact source accounting

Smooth unforced NS on R³, ν>0. U=2E, Z,A,B raw positive moments, m=A/Z,b=B/A,c=Z/U, μ=Z'/Z, Q=A/Z^(5/3), D_Q=(log Q)', s=∫Zdt, W=D_Q/Z. Full physical J_E/A and ¾D3 retained. No raw C4 upper, no forced reversal or global proof.

## Exact derivative
W_s=(D_Q'−μD_Q)/Z². On P>0, p=P/Z, λ=ell/m, r*=1−(1/λ)[5/3+ν(b−5m/3)/p], D_Q=2λp(r*−r). Therefore W_s=2[(λp)'−μλp](r*−r)/Z²+2λp(r*'−r')/Z². Undivided expression valid on all P:
 W_s=2(GA'−νB')/(A Z²)−(10/3)(P'−νA')/Z³−W²−(13/3)(μ/Z)W−(10/9)(μ/Z)².
 Derived by expanding α=A'/A=ZW+(5/3)μ. The −ν B' term cannot automatically be treated as brake: B'=2GB−2νC4 contains −2νC4, yielding positive +4ν²C4/(AZ²). On actual B'≥0, μ≥0, W≥0, one can drop only signed nonpositive −2νB'/(AZ²) and mixed/constant quadratic costs:
 W_s≤[2GA'/(AZ²)−(10/3)(P'−νA')/Z³]−W².
 Remaining exact GA',P' material contractions use D≤3 derivatives after previous integrated viscosity cancellations. If this actual driving term were ≤C on a contiguous interval, scalar Riccati comparison gives W≤max(W_entry,√C) there (C≥0). But actual driver and reentry values are not proved uniformly controlled, so no claimed global cumulative closure. No separate dissipative debit.

Scaling: fixed-ν spatial scale λ gives s→λ^-1 s, W→λW, W_s→λ²W_s. Amplitude/time rescaling with ν→λν gives s→λs, W→λ^-1 W, W_s→λ^-2 W_s. W_s/W² invariant where defined.

## Genuine finite adverse physical cases

Explicit genuine pressure triple-root box of ffaa9e14 (σ=1/1024, exact D=D'=D''=0 where D=(log(A/Z³))') gives W∈(.2442515,.2442521)>0 and W_s∈(−.0106837,−.0106823)<0 on full box, checked exact outward dyadic arithmetic. At exact root W=(4/3)μ/Z, W_s=(4/3)(Z''/Z−2μ²)/Z². So normalized growth decelerates at that witness, not itself nonpositive.

Exact periodic 2D3C family from f5d1706c and previous rational moment archives:
 ε=−2,h=−2,ν=9/814 (D=0), W=34/1221, W_s=2895363/424061440>0. Five signed W_s terms:
 1278627/106015360, −369695/254436864, −1156/1490841, −3757/1490841, −1445/2981682.
 Here P>0,GA>0,n>0, both physical grad channels increasing, S_o=36/13>0, actual Z'>0 record.
 ε=2,h=1/2,ν=1/100, W=290448/2457875, W_s=20681969024/54370345640625>0. Five terms:
 29939008/184340625, −2698816/55828875, −84360040704/6041149515625, −372547968/4931550625, −8586368/355071645.
 Here negative S_o, both physical grad channels increasing and n>0, actual positive growing record. Thus orthogonal negative source does not force W_s≤0.

## Exact outward crossing W=0, then actual regeneration from W<0
Use ε=1,h=5/4, choose exact ν=(GA/A−(5/3)P/Z)/(B/A−(5/3)m)=356/105979. Then D_Q=0 identically at t0. Full recurrence as earlier gives
```json
{
  "U": "105/64",
  "Z": "221/64",
  "A": "753/64",
  "B": "3317/64",
  "P": "23/32",
  "GA": "129/32",
  "nu": "356/105979",
  "Ud": "-19669/847832",
  "Zd": "2303483/1695664",
  "Ad": "13080865/1695664",
  "Bd": "65094329/1695664",
  "Pd": "10911347/13565312",
  "GAd": "131246865/13565312",
  "W": "0/1",
  "Ws": "16061780923886895104/273862574499753863559",
  "AVp": "297999413/187370872",
  "JDp": "543679690166/206970616125",
  "S": "-555/1889",
  "n": "286633027246/879819111675",
  "Dnu": "423916/166413"
}
```
In particular W=0, W_s>0, P,GA,Z',A',n and both physical gradient derivatives strict positive, S_o<0; derivative of D_Q wrt ν=423916/166413>0. Hence neither free W≤0 sector nor r≥r* threshold invariant.

Genuine compact smooth solenoidal R³ localization as in prior proof, tune viscosity from exact localized Q quotient (nonzero denominator), all strict normalized signs persist and W=0 exact. Real smooth local NS. Now choose viscosity slightly *below* this positive tuned value: W(0)<0 due strict derivative, W_s(0)>0 persists. Uniform local smooth dependence on ν over small neighborhood gives W_s≥κ>0 on common positive energy-clock interval, retaining other strict signs (Z',n,grad derivatives positive,S_o<0). Taking decrease sufficiently small ensures W crosses from negative to positive on actual same fluid, finite positive time. This is genuine reactivation after a negative regime, not comparison alone. No mandatory periodic cycle, no infinite replay or cumulative divergence established.

## Finite clocks alone cannot control normalized regeneration
Existing scalar model Z=M~(T−t)^−α,1/2<α<1,A=h0 Z³, Q~h0 Z^(4/3) gives W=(4/3)μ/Z>0, W_s=[3(1−α)/(4α)] W²>0 (exact pure powers), W~const/(s_*−s), s_*=∫Zdt finite. Thus ∫W ds diverges although ordinary energy and weighted gradient clocks finite. Assigned fixed-L scaling profile α=.5 similarly gives .75W²; true nonlinear triad incompatibility already proved. No actual NS singularity.

## Fresh cumulative W selector without raw higher moment
Monotone record-energy ratio ĉ=M/U, ĉ0=M0/U0. Exact dlogĉ=M'/M dt+2νc dt, nonnegative measure (even off-record). For measurable ψ≥0 with ∫_1^∞ψ(y)dy/y finite, on fresh actual source mask satisfying
 (D_Q)_+≤C ψ(ĉ/ĉ0)(M'/M+2νc),
 cumulative ∫ W_+ ds=∫(D_Q)_+dt on this mask ≤ C∫_1^∞ψ(y)dy/y. Includes arbitrary reentries, no mask derivatives, no lower bound for U. Example ψ=y^-a,a>0, bound C/a. On P>0 test exact 2pλ(r*−r)_+; on P≤0 use undivided D_Q. It may overlap old record/energy selectors; use fresh ownership. This is explicit sufficient coverage, not assumed universal or a new asserted open lemma. If every growing-record and off-record necessary contribution to log Q were controlled, Q endpoint criterion follows; actual complement remains open.

All strict finite-data witnesses concern genuine local NS, no infinite fixed-data divergence. No raw C4 upper or double spending.
