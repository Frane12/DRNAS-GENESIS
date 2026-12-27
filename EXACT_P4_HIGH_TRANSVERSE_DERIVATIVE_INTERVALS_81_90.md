# Native P4 sequential audit intervals 81–90

**DOKAZANO:** all ten actual consecutive intervals [0.008,0.009] have strictly positive true high diagonal uncentered transverse curvature derivative. The explicit checked margin on anchored prefix 0<t≤0.009 is
[
 144/25 < Q_H=F2_H/t² <324,qquad 36/25<F2_H'/t<1010 .
]
This is the same exact P4 initial datum and full solution, not a new simulation. No reset. Mixed F2, centered W and original I_b not inferred.

## Actual norm error through requested h=9/1000

Use exact all-mode residual moment ceilings from 2f6a658bfef36142702b1ea29ff99c0248d310ec:
R3≤56000t⁴,R4≤255000t⁴,R5≤1210000t⁴ valid through .01. Same exact degree4 initial center, linear Fourier commutator coefficient upper C3=300,C4=740,C5=1850 under low e3≤1/10 bootstrap with the actual self commutator low e3 factor. These constants were verified over .01 and need not be extrapolated. Anchored integral e_m(t)≤R_m∫_0^t exp(C_m(t-s))s⁴ds with exact initial error zero.

At h=.009, endpoint factors:
* m3: C3 h=27/10<3, integral factor <e³/5<24/5.
* m4: C4 h=333/50=6.66, factor ≤24e^{6.66}/(6.66)^5<3 by e⁷<1536 and rational comparison.
* m5: C5 h=333/20=16.65, factor ≤24e^{16.65}/(16.65)^5<1000 by e^17<8^8·3=50331648 and rational comparison.

Thus e3≤268800t⁵, e4≤765000t⁵, e5≤1210000000t⁵. At h, e3<16/1000000, e4<46/1000000, e5<72/1000; low bootstrap closes. Same verified native center v3<7,v4<13,W0<11,W1<14 through requested h. The full actual e_t³ bound, retaining true viscosity as before, yields
[
 ||e_t||_{dot H3}≤710e3+44e4+
u e5+56000t⁴ <14/1000.
]
Use exact power expressions for the comparisons; the preceding weak ceilings are illustrative. No new higher norm assumption.

## Actual phase coercivity and signed derivative

Same full native coefficient bounds, fixed high receiver H_H and exact cross polynomial from ffd224b...:
||X_{v,0}||>27, ||X_{v,1}||<176, ||X_{v,2}||<985, n=3..7 ceilings [64295,225354,746723,2179282,5069400].
On 0<t≤h,
[
 |H_H/t|<18,quad
 |H_H'-H_H/t|≤86h+826h²+6300h³+14/1000+268800h⁴<87/100.
]
Also ||ω||∞<10 and ||ω_t||∞<39 by original full Wiener polynomial and 8e3,8e_t3 (36+292h+1689h²+9656h³+8·14/1000<39). Actual X=(H_H/t)×ω differs from X_v by ≤10 e3/t+144 e3, so
[
 ||X||>27-176h-985h²-sum_{n=3}^7 c_n h^n-10·268800h^4-144·268800h^5>25 .
]
Therefore Q_H≥||X||²/(||ω||∞²+a)>625/(100+137/256)>144/25 and Q_H<324, exactly as phase-sensitive lower bound. Actual relative derivative formula from 73de526... gives
[
 F2_H'/t ge Q_H[2-2||H_H'-H_H/t||/sqrt{Q_H}-2t||omega_t||_∞/sqrt a]
 > Q_H[2-2·(87/100)/(12/5)-2·(9/1000)39·10/7].
]
The bracket is strictly >1/4 by rational comparison; multiply by Q_H>144/25 to obtain **F2_H′/t>36/25**, not merely the bracket lower bound. Upper estimate 2·324+2·18·(87/100)+2·(9/1000)39(10/7)324<1010.

No negative or zero encountered on 81–90: actual derivative strictly positive including endpoints .008,.009. The next 91–100 remain a separate required check. No extra physical dissipation or J_E/A/¾D3.

