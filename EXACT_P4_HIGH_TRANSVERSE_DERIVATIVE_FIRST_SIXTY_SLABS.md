# Native periodic P4 actual high diagonal transverse F2 derivative through first sixty intervals

**DOKAZANO:** same actual unreset P4 solution, 0<t≤3/500=0.006 (sixty original 1/10000 subintervals), has
[
  (77/5)^2,137/25737 < F2_H/t^2 <324,qquad
  1/5 < F2_H'/t <900 .
]
This is the actual full-orientation, unweighted, uncentered high-diagonal physical storage defined in 8ea5ef3d1faab96246408088c91fb626137fd46d. Its exact relative derivative inequality is in 73de52643fa4c5aa8e2ac128ce7c438e4ff094be. No assumption of later sign. Remaining 40 of first100 have actual positive stock by accepted spectral certificate but not derivative sign from this estimate.

## Sharper exact local NS error coefficient using center Fourier moments

Retain the same native degree4 initial polynomial v(t)=Σ_{n=0}^4 a_n t^n, original initial data exact and residual all-mode, same ν=1/1000. Use W_l(v)=Σ_{k≠0}|k|^l |v_k|, integer ceilings computed from the exact common-denominator Fourier coefficients (see reproduction below). For m=3 or 5, use the actual error equation decomposed into v·∇e+e·∇v+e·∇e. For the first commutator the exact binomial bound
[
 ||p+q|^m-|q|^m| |q|
 lesum_{l=1}^m {mchoose l}|p|^l |q|^{m+1-l}
]
follows from triangle inequality and nonnegative binomial expansion (for negative difference use |q|≤|p+q|+|p| or directly the monotonic scalar mean value |a^m-b^m|≤(b+|p|)^m-b^m with a=|p+q| and b=|q|). As |q|≥1 on nonzero e modes, all derivative orders of e on right are ≤m and controlled by homogeneous dotHm. With e divergence free, principal advective parts in v·∇e and e·∇e cancel under exact energy pairing. For e·∇v, the binomial bound on |p+q|^m gives
[
 |Lambda^m(e·∇v)|_2
 le sum_{l=0}^m {mchoose l}W_{l+1}(v)|e|_{dot H^m}.
]
Thus linear error coefficient
[
 C_m(v)=sum_{l=1}^m {mchoose l}W_l(v)+sum_{l=0}^m {mchoose l}W_{l+1}(v).
]
Self commutator estimated by previously verified symbol constants 6 (m3), 40 (m5), and Fourier Σ|k|^-4<64 yields ≤96e3² and ≤640e5² respectively, since e3≤e5. No pressure derivative loss because receiver is solenoidal and Leray projection selfadjoint.

Exact coefficient Wiener ceilings W_l(a_n), l=0..6:
```
[10,13,16,22,32,47,70]
[18,36,73,157,352,816,1949]
[61,146,374,1024,2948,8844,27487]
[190,563,1778,5920,20644,74964,282125]
[693,2414,8930,34775,141609,599928,2633051]
```
Reproduce after building a_n using same original Python module as 8ea5ef3d1faab96246408088c91fb626137fd46d:
```python
for d,modes in a:
    row=[]
    for l in range(7):
        s=sum(csqrt(k2(k)**l*sum(x*x for x in v)) for k,v in modes.items())
        row.append((s+d-1)//d)
    print(row)
```
Here csqrt(n) is integer ceiling square root, not floating point; all inputs rational or integer.

At h=3/500, direct rational comparison C3(v)<278 and C5(v)<1696. On e5≤1/10 bootstrap, linear+quadratic norm estimates give total coefficients <300 and <1800 respectively. The full actual residual bounds from 73de52643fa4c5aa8e2ac128ce7c438e4ff094be hold here: R3≤1700000t⁴, R5≤510000000t⁴. They use actual residual coefficient support |k_i|≤10 and all original residual orders 0..3 exactly zero.

## True anchored H3 and H5 error across all sixty intervals

Starting at exact e(0)=0 (no restart at any intermediate slab), energy inequalities imply e_m(t)≤R_m∫_0^t exp(C_m(t-s))s⁴ ds. For m=5, C_m h≤54/5=10.8. The sharp endpoint factor bound
[
 t^{-5}int_0^t e^{1800(t-s)}s^4ds
 leint_0^1e^{(54/5)(1-x)}x^4dx
 le 24e^{54/5}/(54/5)^5 <17
]
uses e^{54/5}<e^11<8^5·3=98304 and exact 24·98304/(54/5)^5<17. Thus e5≤8670000000t⁵, at h less than 68/1000<1/10, closing bootstrap. For m=3 use C_m h≤9/5<2, e²<8, and ∫_0^1 x⁴dx=1/5, giving e3≤2720000t⁵. In particular e3<212/10000000 at h. Interpolate exactly e4²≤e3 e5, so e4<1195/1000000 (verified squared rational comparison). These are true actual error norms; no derived upper bound from merely H1.

For true time derivative, v3<7, v4<13, W0(v)<11, W1(v)<14 throughout this short interval. The m3 product estimate |p+q|³≤4(|p|³+|q|³) bounds:
[
 ||v·∇e||_{dot H^3}≤224e3+44e4,quad
 ||e·∇v||_{dot H^3}≤472e3,quad
 ||e·∇e||_{dot H^3}≤32e3^2+32e3e4.
]
Using e3,e4≤1/10 and exact error equation,
[
 ||e_t||_{dot H^3}≤710e3+44e4+
u e5+1700000 t^4 <7/100
]
at h and before. This controls actual pointwise full viscous derivative.

## Quantitative signed geometry bound

Use high coefficient ceilings from 8ea5ef3... and exact h1 norm between 16 and17. On 0<t≤h,
[
 ||H_H/t-h1||_2 ≤86h+413h²+2100h³+2720000h^4 <535/1000,
]
hence 77/5<||H_H/t||<18. Direct derivative difference rather than separate triangle bounds:
[
 ||H_H'-H_H/t||_2≤86h+826h²+6300h³+7/100+2720000h^4 <621/1000.
]
Additionally ||ω||∞<10 by initial <47/5 plus 36h+146h²+563h³+2414h⁴+8e3; ||ω_t||∞<39 by 36+292h+1689h²+9656h³+8||e_t||dotH3. All comparisons are rational. No approximate eigenvalue rounding.

Thus A_a≥λI, λ=137/25737, Q_H=F2_H/t² satisfies Q_H>λ(77/5)^2>121/100 and Q_H<324. In the exact relative derivative inequality (73de526...), its lower coefficient is
[
 2-rac{2(621/1000)}{11/10}-2(3/500)39(10/7)>1/5.
]
Since Q_H>1, F2_H′/t>1/5. Upper inequality gives F2_H′/t<2·324+2·18·(621/1000)+2(3/500)39(10/7)324<900.
This is strict positive high-diagonal storage derivative on **sixty** actual original consecutive intervals, from initial exact zero, not a series of reset certificates or a finite difference. No sign asserted for mixed cross or centered W; the actual full F2 and original signed alpha closure remain open. No new physical dissipation or physical reserve debit. Periodic continuum only.

