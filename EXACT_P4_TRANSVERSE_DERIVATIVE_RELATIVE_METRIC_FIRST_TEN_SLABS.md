# Native P4 high-diagonal transverse F2 derivative: exact relative orientation and first ten slabs

**DOKAZANO:** same actual native periodic P4 solution, 0<t≤1/1000 (ten original 1/10000 subintervals), has
[
  (159/10)^2,137/23241 < F2_H/t^2 <324,qquad
  13/10<F2_H'/t<700 .
]
This strengthens origin-only proof 8ea5ef3d1faab96246408088c91fb626137fd46d. It is the true unweighted, uncentered high-diagonal transverse geometry, with full time-dependent orientation and NS dynamics, not total or mixed F2 or centered W. Other 90 subintervals retain previous strict-positive stock implication from spectral certificate; their derivative is not certified here.

## Relative metric derivative (exact)

For ω full, a=137/256, N=(ω,√a)/√(|ω|²+a), and A_a=(I−NNᵀ)|_{R³}, embed any h∈R³ as (h,0). With q=h·A_a h, |h·N′|≤√q |N′| since N′⊥N; |h·N|/√q≤|ω|/√a by decomposing h parallel and perpendicular to ω (at ω=0 the numerator vanishes). Also |N′|≤|ω_t|/√(|ω|²+a). Therefore
[
 |hcdot (partial_t A_a)h|=2|(hcdot N)(hcdot N')|
 le 2|omega_t|q/sqrt a.
]
No singular division occurs because a>0, and h=0 is trivial. This improves the raw operator bound for the differentiated storage. For fixed high projector H_H=∇²curl P_Hu, write Q_H=F2_H/t²=∫(H_H/t):A_a(H_H/t). Differentiating exactly:
[
 2Q_H-2sqrt{Q_H}|H_H'-H_H/t|_2
   -2t|omega_t|_infty Q_H/sqrt a
 le F2_H'/t
 le
 2Q_H+2sqrt{Q_H}|H_H'-H_H/t|_2
   +2t|omega_t|_infty Q_H/sqrt a.
]
This relative metric estimate avoids wasting the small eigenvalue of A_a in the orientation-motion term.

## Extend same polynomial error without resetting history

Use exact original degree4 v, its coefficients and integer ceilings previously archived in 8ea5ef3d1faab96246408088c91fb626137fd46d, up to h=1/1000. Their H3, H5, W0=Σ|a_n(k)| and W1=Σ|k||a_n(k)| integer ceilings are
```
H3=[6,21,87,413,2100]
H5=[11,105,712,4950,34424]
W0=[10,18,61,190,693]
W1=[13,36,146,563,2414]
H4=[12,84,522,3304,21000]
```
where H4_j≤2(j+1)H3_j follows from actual coefficient support. W0 was obtained exactly by sum of ceilings of √(sum of squares of six real Fourier numerators), divided by exact common denominator and rounded up. This uses exactly the same integer Fourier coefficients and reproduction script as the first-slab archive (use k² exponent zero for W0).

To avoid extrapolating any numerical first-slab error, bound the actual full residual coefficient norms directly. Orders n<4 vanish exactly. For n=4..8 use
[
 ||r_n||_{dot H3}≤
 4sum_{i+j=n,0≤i,j≤4}(H3_i W1_j+W0_i H4_j)
 +1_{n=4}
u H5_4 .
]
Full nonlinear convolution and Leray projection contraction justify this via |p+q|³≤4(|p|³+|q|³), no mode truncation. Exact integer ceilings n=4..8:
[1627103,3890036,12078572,33835816,78489600].
For 0≤t≤1/100 this gives ||r(t)||dotH3<1700000t⁴ by direct rational comparison. The proved full residual support |k_i|≤10 implies ||r(t)||dotH5<510000000t⁴.

On 0≤t≤1/1000 the original polynomial norm ceilings still imply v5<12, v3<7, v6<23, W1(v)<14; under e5≤1, u5<13,u3<8. The same full NS H5 error commutator bound from 8ea5ef3 gives C≤9888<10000. Mean-zero true error e(0)=0; by exact energy inequality on smooth prefix,
[
 ||e(t)||_{dot H^5}≤510000000int_0^t e^{10000(t-s)}s^4ds .
]
Keep the actual endpoint anchor rather than the crude exp bound:
[
 t^{-5}int_0^t e^{10000(t-s)}s^4ds
 le int_0^1e^{10(1-x)}x^4dx
 le e^{10}int_0^infty e^{-10x}x^4dx
 =24e^{10}/10^5<8
]
since e²<8. Therefore e5≤4080000000t⁵, at t=1/1000 strictly below 1; bootstrap closes without reset. Same full e_t equation gives e_t3≤2000e5+1700000t⁴, using v4<13 and other same constants. In particular full viscous derivative actually controlled.

Let h1=∇²curl P_H a_1; 16<||h1||<17 by exact ||h1||²=16949/64. For all positive t≤h:

* ||H_H/t−h1|| ≤86h+413h²+2100h³+4080000000h⁴ <91/1000.
* ||H_H′−h1|| ≤172h+1239h²+8400h³+2000·4080000000h⁵+1700000h⁴ <182/1000.
* Hence ||H_H′−H_H/t||<273/1000.
* ||ω||∞<19/2 by ||ω0||∞<47/5 plus exact polynomial W1 difference and 8e5.
* ||ω_t||∞<37 by differentiated W1 polynomial sum plus 8e_t3.

All are rational comparisons. Thus A_a≥λI, λ=137/23241, and 159/10<||H_H/t||<18; so λ(159/10)²<Q_H<324, in particular Q_H>1. With 1/√a<10/7, the relative derivative bracket above is
[
 2-2(273/1000)/sqrt{Q_H}-2t·37·10/7
 >2-546/1000- (2·37·10)/(7000)>13/10 .
]
Since Q_H>1, F2_H'/t>13/10. Upper bracket with Q_H<324 and √Q_H<18 gives
2·324+2·18·273/1000+ (2·37·10)/(7000)·324 <700.
The derivative includes actual diffusion, advection, pressure via Leray, strain and the derivative of actual full orientation. No claim beyond t=1/1000 for its sign. No extra physical dissipation or J_E/A or reserve expenditure.

