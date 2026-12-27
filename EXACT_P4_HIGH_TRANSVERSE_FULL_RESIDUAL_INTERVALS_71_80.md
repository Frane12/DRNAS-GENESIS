# Native P4 sequential audit intervals 71–80: exact full residual moments

**DOKAZANO:** all ten requested intervals [0.007,0.008] of the same actual unreset P4 trajectory have strictly positive true high diagonal uncentered transverse derivative. In fact for anchored 0<t≤0.008,
[
 144/25 < F2_H/t² <324,qquad 2/5 < F2_H'/t <1000 .
]
This is the actual full-vorticity orientation A_a and fixed high P_H from earlier archives; no result for raw full mixed/centered derivative or signed alpha I_b. No physical budget spent.

## Exact residual reconstruction (no unused mode cut)

Reconstruct same native degree4 v, its exact initial state and full Fourier coefficients, with common-denominator integer arithmetic. For n=4..8 compute all modes of residual
r_n=−ΠΣ_{i+j=n} raw(a_i,a_j)−1_{n=4}diffusion(a_4)
in original module convention (raw already includes −i advection; sign irrelevant for norm). Orders n<4 vanish exactly from original construction. Direct exact integer evaluation of Σ|k|^{2m}|r_n(k)|² (m=3,4,5), then integer ceiling of square root, yields:

| n | actual nonzero residual modes | ceil H3 | ceil H4 | ceil H5 |
|---:|---:|---:|---:|---:|
|4|2132|54972|249208|1179270|
|5|3092|88864|463753|2506724|
|6|4588|276556|1550348|9038234|
|7|6492|762579|4707746|30105254|
|8|8852|1767386|11794331|81634152|

This improves the previous crude support-only residual transfer by direct norms. For reproduction, use exact a_n built as in 8ea5ef3d1faab96246408088c91fb626137fd46d with original module arithmetic:
```python
for n in range(4,9):
    N=projection(coeffsum([(*raw(a[i],a[n-i]),Q(1))
                          for i in range(5) if 0<=n-i<=4]))
    ops=[(*N,Q(-1))]
    if n==4:ops.append((*diffusion(a[4]),Q(-1)))
    r=coeffsum(ops)
    verify(r)
    print(n,len(r[1]),*(ceiling_norm(r,m) for m in (3,4,5)))
```
where ceiling_norm is the exact integer routine archived in 8ea5ef3... using csqrt. At t≤1/100 direct rational polynomial comparisons give
||r(t)||dotH3<56000t⁴, ||r(t)||dotH4<255000t⁴, ||r(t)||dotH5<1210000t⁴.

## Anchored actual norm carry through h=1/125

As in ffd224b..., after splitting exact center and self error commutator, coefficients C3≤300,C4≤740,C5≤1850 on e3≤1/10; these hold for any t≤1/100 from exact Wiener coefficient bounds, not assumed future true high norm. Self commutator retains low e3 factor. For this h=0.008 use e_m(t)≤R_m∫_0^t e^{C_m(t-s)}s⁴ds from exact e(0)=0:
* m3: C3 h=12/5<3 gives endpoint factor ≤e³/5<24/5.
* m4: C4 h=148/25=5.92, endpoint factor ≤24e^{5.92}/(5.92)^5<2 using e⁶<512 and exact rational comparison.
* m5: C5 h=74/5=14.8, endpoint factor ≤24e^{14.8}/(14.8)^5<220 using e^15<8^7·3=6291456 and exact comparison.

Thus
[
 e3≤268800t^5,quad e4≤510000t^5,quad e5≤266200000t^5.
]
At h, e3<9/1000000, e4<17/1000000, e5<9/1000; low bootstrap closes. Same true full time derivative estimate as earlier (v3<7,v4<13,W0<11,W1<14 and actual e3,e4<1/10) gives
[
 ||e_t||_{dot H3}≤710e3+44e4+
u e5+56000t⁴<73/10000.
]
All error and coefficient comparisons rational.

## Actual phase and signed derivative

Reuse exact native center cross coefficients and reproducible complete convolution from ffd224b...:
X_v=(∇²curlP_Hv/t)×curl v; ||X_{v,0}||>27, ||X_{v,1}||<176, ||X_{v,2}||<985 and n=3..7 ceilings [64295,225354,746723,2179282,5069400].
At h=0.008:
* B_h=H_H/t has norm <18 by 17+86h+413h²+2100h³+268800h⁴<18;
* ||H_H′−B_h||≤86h+826h²+6300h³+73/10000+268800h⁴<76/100;
* ||ω||∞<10 by initial <47/5 plus center Wiener difference and 8e3; ||ω_t||∞<39 by 36+292h+1689h²+9656h³+8(73/10000)<39.

Actual phase cross X=B_h×ω differs by at most 10 e3/t+18·8 e3, hence exact rational lower:
[
 ||X||_2>27-176h-985h²-sum_{n=3}^7 c_n h^n-10·268800h^4-144·268800h^5>25 .
]
With a=137/256, Q_H=∫(|X|²+a|B_h|²)/(R+a)>625/(100+a)>144/25 and Q_H<324.

Then exact relative actual orientation derivative bound from 73de526... yields
[
 F2_H'/t ge Q_H[2-2||H_H'-B_h||/sqrt{Q_H}-2t||omega_t||_∞/sqrt a]
 > Q_H[2-2·(76/100)/(12/5)-2·(1/125)39·10/7]>2/5
]
since bracket>2/5 and Q_H>1. Upper inequality gives F2_H′/t≤2·324+2·18·(76/100)+2·(1/125)39(10/7)324<1000.

All actual intervals 71–80 including t=.007,.008 are therefore strictly positive for this derivative. No negative or zero encountered; outside scope remains sign-unverified. The proof uses entire prefix from t=0, no restart and no prior numerical center error erased. The next 81–90 require their own checked margin. No J_E/A or ¾D3 expenditure, and no global regularity claim.

