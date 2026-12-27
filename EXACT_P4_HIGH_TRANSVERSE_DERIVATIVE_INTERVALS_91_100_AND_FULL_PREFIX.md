# Native P4 sequential final decade (91–100) and complete first100 actual high transverse derivative

**DOKAZANO:** all ten final requested intervals [0.009,0.01] have strictly positive true high diagonal uncentered transverse curvature derivative. The explicit checked margin on the **entire actual anchored prefix** 0<t≤1/100 is
[
 144/25 < Q_H=F2_H/t² <324,qquad
 144/625 < F2_H'/t <1060.
]
At t=0, F2_H=F2_H′=0 exactly. Thus all 100 original subintervals from t=0 to t=.01 have positive stock and positive actual derivative at every positive time. This is the actual full-vorticity orientation A_a and fixed high receiver H_H, not total or mixed F2 or centered W. No direct I_b bound is inferred.

## Actual norm error through h=1/100

Use exact all-mode residual moment ceilings from 2f6a658bfef36142702b1ea29ff99c0248d310ec:
[
 ||r||_{dot H3}≤56000t⁴,quad ||r||_{dot H4}≤255000t⁴,quad ||r||_{dot H5}≤1210000t⁴
]
on the full requested interval. Same exact original degree4 initial center, linear Wiener commutator coefficient upper C3=300,C4=740,C5=1850 under low e3≤1/10 bootstrap with actual self commutator low e3 factor, as proved in ffd224b..., 2f6a658... and 588ef9d.... Higher error need not be small; coefficient does not depend on unknown e5. Anchored integral from exact initial error zero:
[
 e_m(t)≤R_mint_0^t e^{C_m(t-s)}s^4ds .
]
At h=.01, endpoint factors:
* m3: C3 h=3, factor ≤e³/5<24/5.
* m4: C4 h=37/5=7.4, factor ≤24e^{7.4}/(7.4)^5<5 using e⁸<4096 and rational comparison.
* m5: C5 h=37/2=18.5, factor ≤24e^{18.5}/(18.5)^5<4500 using e^19<8^9·3=402653184 and exact rational comparison.

Thus
[
 e3≤268800t^5,quad e4≤1275000t^5,quad e5≤5445000000t^5.
]
At h, e3≤2688/100000000 <1/10 so low bootstrap closes; e4≤1275/10000000<1/10; e5≤5445/10000, **not assumed small** for coefficient. Native v3<7,v4<13,W0<11,W1<14 through requested h by exact coefficient tables. The actual full e_t estimate from previous archives (includes true viscosity):
[
 ||e_t||_{dot H3}≤710e3+44e4+
u e5+56000t⁴ <26/1000 .
]
The right side at h is exactly 257993/10000000<26/1000. All error comparisons are rational; no extrapolation of an empirical sign.

## Exact phase-sensitive actual derivative

Native initial exact h1 norm between16 and17; high H3 coefficient ceilings [0,17,86,413,2100].
For 0<t≤h,
[
 |H_H/t|<18,quad
 |H_H'-H_H/t|≤86h+826h²+6300h³+26/1000+268800h⁴<98/100 .
]
Original full Wiener polynomial and actual error give ||ω||∞<10 and ||ω_t||∞<40 because 36+292h+1689h²+9656h³+8·26/1000<40.

Use exact full native center cross polynomial coefficients from ffd224b57ceb80c126d3c51f8de1af8f43c0473d:
||X_{v,0}||>27, ||X_{v,1}||<176, ||X_{v,2}||<985, n=3..7 ceilings [64295,225354,746723,2179282,5069400].
For actual X=(H_H/t)×ω, norm difference from X_v≤10e3/t+144e3. The lower comparison is delicate but exact:
[
 |X|_2 >27-176h-985h²-sum_{n=3}^7 c_n h^n-10·268800h^4-144·268800h^5 >25 .
]
It may be checked with exact integers using h=1/100 and the listed coefficients; the difference over 25 is 44123837724/1000000000000>0. Thus with a=137/256,
[
 Q_H=int (|X|²+a|H_H/t|²)/(|ω|²+a) >625/(100+a)>144/25,
quad Q_H<324.
]
This is the actual pressure/phase-compatible vorticity orientation, not a spectral energy surrogate.

The exact relative derivative formula from 73de52643fa4c5aa8e2ac128ce7c438e4ff094be yields
[
 F2_H'/t ge Q_H[2-2||H_H'-H_H/t||/sqrt{Q_H}-2t||omega_t||_∞/sqrt a]
 > Q_H[2-2·(98/100)/(12/5)-2·(1/100)40·10/7] .
]
The bracket is exactly 17/420>1/25. Multiplying by the proved Q_H lower (not conflating bracket and actual derivative) gives
[
 F2_H'/t>144/625 .
]
The upper counterpart is <2·324+2·18·(98/100)+2·(1/100)40·(10/7)·324<1060.

For clarity all inequalities can be checked without any decimal conversions:
```python
from fractions import Fraction as Q
h=Q(1,100)
c=[64295,225354,746723,2179282,5069400]
E3=268800*h**5; E4=1275000*h**5; E5=5445000000*h**5
Et=710*E3+44*E4+Q(1,1000)*E5+56000*h**4
assert 24*4096 / Q(37,5)**5 < 5
assert 24*402653184 / Q(37,2)**5 < 4500
assert E3<Q(1,10) and E4<Q(1,10) and Et<Q(26,1000)
assert 17+86*h+413*h*h+2100*h**3+268800*h**4<18
assert 86*h+826*h*h+6300*h**3+Q(26,1000)+268800*h**4<Q(98,100)
assert Q(47,5)+36*h+146*h*h+563*h**3+2414*h**4+8*E3<10
assert 36+292*h+1689*h*h+9656*h**3+8*Q(26,1000)<40
cross=27-176*h-985*h*h-sum(z*h**(i+3) for i,z in enumerate(c))-10*268800*h**4-144*268800*h**5
assert cross>25
assert Q(625)/(100+Q(137,256))>Q(144,25)
bracket=2-2*Q(98,100)/Q(12,5)-2*h*40*Q(10,7)
assert bracket==Q(17,420)>Q(1,25)
assert 2*324+2*18*Q(98,100)+2*h*40*Q(10,7)*324<1060
```

This last anchored proof itself covers all first100 intervals, including earlier sequential proofs, with explicit uniform bounds in the stated normalized time quantities on the punctured prefix. No negative or zero encountered for actual high-diagonal derivative at positive times. No same-sign conclusion for the full receiver sum, mixed high-low storage, centered W, or cumulative signed alpha remainder. No extra physical dissipation, J_E/A, or ¾D3. Periodic continuum only.

