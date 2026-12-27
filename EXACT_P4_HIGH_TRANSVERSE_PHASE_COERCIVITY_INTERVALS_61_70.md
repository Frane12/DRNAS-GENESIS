# Native P4 sequential phase/coercivity audit: intervals 61–70

**DOKAZANO:** on the actual same unreset original P4 solution, all ten requested intervals [0.006,0.007] (and indeed the full anchored prefix 0<t≤0.007) have strictly positive true high diagonal uncentered transverse curvature derivative. The explicit estimate is
[
 144/25 < F2_H/t^2 <324,quad F2_H'/t>2/5.
]
There is no sign crossing in these ten intervals. Full F2, mixed terms, centered W and original I_b remain separate and open. No inference to arbitrary ℝ³ trajectories.

## Exact phase-sensitive coercivity

Keep same high H_H=∇²curl P_Hu, a=137/256, B_h=H_H/t, full ω. For each of the 9 Hessian spatial pairs take vector cross product with ω. Pointwise algebra:
[
 Q_H=F2_H/t²=intrac{|B_h	imes ω|²+a|B_h|²}{|ω|²+a}
 ge rac{|B_h	imes ω|_2²}{|omega|_infty²+a}.
]
This retains actual phase and polarization information, not only the previous spectral eigenvalue estimate.

For exact native center v=Σa_n t^n, set X_v=(∇²curl P_H v/t)×curl v, a polynomial of degree7 because high a0=0. Exact coefficient squared norms computed by complete Fourier cross-product convolution:
```
n=0: 437614704000000 / 589824000000       (norm >27)
n=1: 1708854294334659508974077390250000 / 55339272812888064000000000000 (norm <176)
n=2: 12624133852925201434644623441957336463965210153550000000 / 13027536040006336283018315956224000000000000000 (norm <985)
```
For n=3..7 use simple full signed-polynomial norm bounds Σ_{i-1+j=n} highH3_i W1_j (not removing cross terms from low coefficients). Ceilings [64295,225354,746723,2179282,5069400]. All original a_n and Fourier conventions as in exact origin archives. To reproduce the first three exact coefficients using original Python module's common-denominator arrays already built in 8ea5ef3...:
```python
def cmul(a,b,c,d):return a*c-b*d,a*d+b*c
def vcross(u,v):
    o=[]
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        R,I=cmul(u[2*j],u[2*j+1],v[2*l],v[2*l+1])
        S,T=cmul(u[2*l],u[2*l+1],v[2*j],v[2*j+1])
        o.extend([R-S,I-T])
    return tuple(o)
def curl_num(k,v):
    o=[]
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        o.extend([-(k[j]*v[2*l+1]-k[l]*v[2*j+1]),k[j]*v[2*l]-k[l]*v[2*j]])
    return tuple(o)
for n in range(3):
    den=math.lcm(*(a[i][0]*a[n+1-i][0] for i in range(1,n+2)))
    S=0
    for p0 in range(3):
        for p1 in range(3):
            C={}
            for i in range(1,n+2):
                j=n+1-i; di,mi=a[i];dj,mj=a[j]
                f=den//(di*dj)
                for k,v in mi.items():
                    if k2(k)<=4:continue
                    H=tuple(-k[p0]*k[p1]*x*f for x in curl_num(k,v))
                    for l,w in mj.items():
                        key=tuple(x+y for x,y in zip(k,l))
                        addmode(C,key,vcross(H,curl_num(l,w)))
            S+=sum(x*x for v in C.values() for x in v)
    print(S,den*den) # exact fractions above; any common reduction is equivalent
```
Note cross product complex arithmetic is bilinear (not conjugating). Parseval squared norm afterwards uses complex magnitude as in original Fourier convention.

## Exact error carry through h=7/1000; no small future H5 assumption

Use same all-order residual bounds R3<1700000t⁴, R4<30600000t⁴ (support |k|²≤300<18²), R5<510000000t⁴, same exact initial center from previous archives. Exact W_l coefficient ceilings in 919cbae... give linear C3(v)<285, C4(v)<707, C5(v)<1773 over h≤1/100. The H4 symbol bound | |p+q|⁴−|q|⁴ |≤16|p|(|p|³+|q|³) follows from mean value and (a+b)^3≤4(a³+b³). Self error commutator for m=3,4,5 is ≤(96,256,640) e3 e_m, respectively, **not proportional to the higher norm squared**: keep one low derivative ℓ1 factor ≤8e3 in each convolution. Thus under e3≤1/10 the actual norm differential inequalities use C3≤300,C4≤740,C5≤1850. Bootstrap solely low e3; do not require e4/e5 small to get their evolution.

From exact e(0)=0:
* e3≤1700000t⁵·e^{2.1}/5 <8160000t⁵ using e³<24.
* e4≤30600000t⁵·24e^{5.18}/(5.18)^5 <122400000t⁵, using e^6<512 and rational comparison <4.
* e5≤510000000t⁵·24e^{12.95}/(12.95)^5 <30600000000t⁵, using e^13<786432 and rational comparison <60.

All normalized integral factors use ∫_0^1e^{C h(1-x)}x⁴dx and the upper bound extending ∫_0^∞e^{-C h x}x⁴dx when appropriate. At h, e3<138/1000000, e4<206/100000, e5<515/1000. Low bootstrap closes; e5 actual bound finite here, not smallness assumption. The true e_t H³ estimate from 919cbae (v3<7,v4<13,W0<11,W1<14,e3,e4<1/10) gives
[
 ||e_t||_{dot H3}≤710e3+44e4+
u e5+1700000t⁴ <193/1000.
]
These estimates remain on the same initial-to-terminal history with exact starting polynomial, no resampling at .006. They control actual full higher time derivative; viscosity remains in the true derivative.

## Rational margins on requested decade

At h, highH3 ceilings [0,17,86,413,2100] and exact first coefficient norm between16 and17 give
[
 |B_h|_2<18,quad
 |H_H'-B_h|_2
 ≤86h+826h²+6300h³+193/1000+8160000h^4 <86/100.
]
Also ||ω||∞<10 and ||ω_t||∞<40 using original Wiener bounds of v and 8e3,8e_t3. The actual X=B_h×ω differs from X_v by ≤(e3/t)||ω||∞+||∇²curl P_Hv/t||₂·8e3. Conservatively bound ||∇²curl P_Hv/t||<18. Thus uniformly on 0<t≤h,
[
 |X|_2 >
 27-176h-985h²-sum_{n=3}^7 c_n h^n-10·8160000h^4-18·8·8160000h^5 >25
]
by rational comparison (c_n ceilings above). Consequently Q_H>625/(100+a)>144/25, and Q_H≤||B_h||²<324.

Use the actual relative orientation derivative identity from 73de526...; for every vector h embedded in augmented coordinates, |h·A_a′h|≤2|ω_t| (h·A_a h)/√a. Correctly retaining both true changing matrix and actual signed H_H derivative:
[
 F2_H'/t ge Q_Hleft[2-2|H_H'-B_h|_2/sqrt{Q_H}-2t|omega_t|_infty/sqrt aight]
 > Q_H(2-2·(86/100)/(12/5)-2·(7/1000)40·10/7)
 >2/5.
]
The bracket alone is >2/5, and Q_H>1. This verifies strictly positive derivative on **every** requested interval 61–70, including endpoints .006,.007, and earlier punctured prefix. No numerical sign classification, no artificial reset, no extra physical dissipation. The next 71–80 need a separately checked bound (not implied by this proof).

