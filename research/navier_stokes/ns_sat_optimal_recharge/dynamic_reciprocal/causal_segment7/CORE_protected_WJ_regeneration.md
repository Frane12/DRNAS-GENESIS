# CORE protected W_J exact regeneration boundary and raw-C4-free Riccati law

Smooth unforced 3D NS on R³, ν>0. U=2E, Z,A,B raw positive moments, m=A/Z,b=B/A,c=Z/U, Δ=m−c, γ=c/m, V=B/A−m, j=J_E/A=V+Δ²/m, n=GA/A−νc(3−γ). μ=Z'/Z, Q=A/Z^(5/3), s=∫Zdt, W=(log Q)'/Z. Protected W_J=W+2ν(j−c)/Z=2n/Z−(5/3)μ/Z. Exact
 (log(UQ))_s+2νj/Z=W_J.
 Full true j stays on left, no additional physical debit.

## Independent exact rational boundary verification

Same exact periodic 2D3C family from f5d1706c: ε=1,h=5/4, ν=7849800/1219392661. All generated Fourier temporal modes retained via recurrence. Exact results:
```json
{
  "U": "105/64",
  "Z": "221/64",
  "A": "753/64",
  "B": "3317/64",
  "P": "23/32",
  "GA": "129/32",
  "nu": "7849800/1219392661",
  "Ud": "-216850725/4877570644",
  "Zd": "25090581503/19510282576",
  "Ad": "144282759969/19510282576",
  "Bd": "719048165201/19510282576",
  "Pd": "123263551005/156082260608",
  "GAd": "1496070567711/156082260608",
  "W": "460811777024/202922790894993",
  "Ws": "179554039942625562343331889152/3033420884426494976670498626943",
  "AVp": "2996749082747/2155886224648",
  "JDp": "2443713683496698/990360234447675",
  "S": "-555/1889",
  "n": "1135320430/3658177983",
  "j": "12417056/8301825",
  "full": "92041494686/306067557911",
  "g": "454128172/1219392661",
  "WJ": "0/1",
  "WJalt": "0/1",
  "WJs": "699352433777487020195676160/12085342169029860464822703693",
  "WJnu": "156082260608/405469434825"
}
```
Both independent W_J definitions yield exact zero; W_J_s=699352433777487020195676160/12085342169029860464822703693>0, ∂νW_J=156082260608/405469434825>0. W>0,W_s>0,Z'>0,A'>0,n>0,full n−νj>0,both physical grad channels increasing,S_o<0. No forced dominance of negative orthogonal source.

Derive viscosity tuning directly:
 W_J=2[GA/A−(5/3)P/Z−ν(c(3−γ)−(5/3)m)]/Z.
 Exact ν quotient [GA/A−(5/3)P/Z]/[c(3−γ)−(5/3)m], derivative ∂νW_J=[(10/3)m−2c(3−γ)]/Z. This formula uses initial moments, not fitted numerical zero.

## Explicit nonzero 3D pressure extension

Use ε=1,h=5/4,σ=1/1024 exact, u=(σ sin z,sin x,w(x,y)), w=sin y−ε sin x cos y+h cos2x sin y. Same actual quotient viscosity ≈.00643741445373671, positive. Exact pressure source 2σ cos z ∂x w nonzero, no reduced fluid model. Full imaginary Fourier coefficients, exact Leray projection and complete temporal jet modes 14,42,122,320,646, outward dyadic arithmetic 2^-96. Companion checker 15 strict comparisons passed:
 W_J identity zero by quotient (numerical enclosure ±4.3×10^-28),
 W_J_s≈.05786781741220846>0, ∂νW_J≈.3849421396215737>0,
 W≈.00227085154>0,W_s≈.05919191496>0,
 Z'≈1.28601958,A'≈7.39522175, both grad derivatives ≈1.39003657,2.46750482 >0,
 n≈.31035159,full n−νj≈.30072314,S_o≈−.2938062<0.
 Exact pressure-bearing periodic field, not a numerically rounded boundary. Compact smooth solenoidal R³ localization as previous proofs with exact localized ν quotient (denominator bounded away zero) preserves all strict normalized signs and W_J=0. Flat core preserves nonzero pressure source. Real local NS existence. Choose viscosity slightly below exact tuned positive ν: W_J(0)<0 by strict derivative, W_J_s(0)>0 and all other strict signs persist. Uniform local smooth dependence on ν over small compact neighborhood gives W_J_s≥κ>0 on common positive energy-clock interval; sufficiently small decrease yields same actual fluid crossing W_J<0→W_J>0, no reset, while two physical channels grow and S_o<0. This is finite local regeneration, not an infinite recurrence counterexample.

## Exact protected Riccati decomposition, no raw C4

Let w=W_J,x=μ/Z,C=νc/Z,J=νj/Z (C,J here normalized scalar rates), γ=c/m. Define F=2GA'/(AZ²)−(10/3)(P'−νA')/Z³. Exact 
 W_J_s=[2(n'−μn)−(5/3)(μ'−μ²)]/Z².
 Uses n' from eb5907cc, μ'=2(P'−νA')/Z−μ², full material GA',P' use at most D³u after exact integrated viscous contractions; no B' term, unlike W_s.

With ξ=GA/A, h=P/Z−νΔ, Dcov=(A'/A−Z'/Z)/2, exact n'=GA'/A−2ξ(ξ−νb)−2νc[(3−2γ)h+γDcov].
 In normalized variables:
 ξ/Z=(w+5x/3)/2+C(3−γ);
 νb/Z=J+C(2−γ);
 h/Z=x/2+C;
 Dcov/Z=w/2+x/3−J+C.
 Substitute and collect:
 w_s=F−w²−(13/3)xw−(10/9)x²
      +(2J−8C)w+[(10/3)J+(6γ−58/3)C]x+12CJ−8(3−γ)C².
 No additional dissipation. Exact substitution on rational boundary above yields exactly the same W_J_s fraction (zero discrepancy); F=308437104708820008465498112/4028447389676620154940901231. On actual record with w≥0,x≥0, pure C terms are nonpositive (γ≤1), but J mixed terms may feed normalized regeneration. Dropping only their nonpositive counterparts gives upper F−w²+2Jw+(10/3)Jx+12CJ. Completing square −w²+2Jw yields J², not controlled by prior finite clocks. Do not spend J twice or assert Riccati dominance; no raw C4 upper, but remaining signed source/correlation not closed.

## Cumulative arbitrary visits
Exact ∫ W_J ds=log(UQ/(U0Q0))+2ν∫jdt. At true record UQ≥M^(1/3); finite signed upper prefix integral suffices for bounded M while retaining j≥0. On genuine growing record, W_J≤(1/3−ε)μ/Z can absorb part of existing record log with positive margin, equivalent to earlier n≤(1−ε/2)g criterion, no extra debit. For arbitrary visits fresh actual sector Z(W_J)_+≤C0 ψ(ĉ/ĉ0)(M'/M+2νc), ĉ=M/U monotone, ψ≥0 integrable dlog on [1,∞), gives finite ∫(W_J)_+ds over selector by exact monotone Stieltjes substitution; not automatic. Remaining complement includes off-record transfers and excessive regeneration, no claim of total coverage. Scalar clock countermodel Z=M~(T−t)^−α,1/2<α<1,A=h0 Z³,B=(1+v0)A²/Z,E→positive yields W_J~2ν(1+v0)h0 Z≫μ/Z and ∫W_J ds~∫Z²dt divergent despite finite ∫Z,a, weighted joint bounds. Previous assigned fixed-L profile has genuine nonlinear triad obstruction. Not actual singular NS. Finite actual boundary crossing disproves invariance only, not global cumulative proof. Full J_E/A and ¾D3 untouched.
