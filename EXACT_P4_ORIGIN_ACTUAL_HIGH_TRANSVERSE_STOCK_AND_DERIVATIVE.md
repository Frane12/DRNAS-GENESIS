# Native periodic P4: real uncentered high transverse curvature birth and positive material-storage derivative

**DOKAZANO:** on the exact native P4 first punctured interval 0<t≤1/10000, the actual unweighted high-shell diagonal transverse curvature storage F2_H has a strictly positive quantitative lower bound proportional to t², and its true full time derivative is >t/4. The accepted separate spectral certificate moreover proves that F2_H>0 throughout 0<t≤1/100 (but does not by itself prove derivative positivity beyond first slab). Mixed and centered transverse terms and the original signed alpha closure remain **OPEN**.

## Data and definitions

Use the original mean-zero periodic P4 data and full NS (ν=1/1000). The exact degree4 initial center v(t)=Σ_{n=0}^4 a_n t^n, a_0=u(0) exactly, all exterior residual modes included, is the one independently hash-verified in P4 archive 794327f965689d65dae6ec006d74aabc287f5771 and successful run 52129012101. In particular with h=1/10000, residual r=v_t+Π(v·∇v)+νLv satisfies
||r(t)||dotH3 ≤ R3c t⁴, R3c=31166080354786071379585722732743/25000000000000000000000000 <1250000.
The archive also establishes ||u−v||dotH3≤c5 t⁵, c5<274000 on this slab, and the low-mediated selected spectral positive certificate on all 0<t≤1/100, with equality at t=0.

Using actual full ω=curl u and fixed high Fourier projector P_H:|k|>2, let H_H=∇²curl P_Hu. For a=137/256, define A_a(ω)=I−ωωᵀ/(|ω|²+a), and
[
  F2_H(t)=int H_H:A_a(omega)H_H
]
where the matrix acts on the vector index of each spatial derivative pair. This is the high-diagonal physical geometry; not the mixed high-low term, complete F2, centered W F2, nor any spectral transfer. The spatial integral is normalized consistently with the original periodic Fourier norm.

## Exact coefficient bounds and initial first-order high birth

From the same original module (path below), common-denominator exact integer reconstruction gave coefficients with mode counts [20,92,308,684,1276], denominator bit counts [5,16,44,78,124]. The following integer ceilings suffice:

| coefficient n | 0 |1 |2 |3 |4 |
|---|---:|---:|---:|---:|---:|
| ||a_n||dotH3 |6|21|87|413|2100|
| ||P_H a_n||dotH3 |0|17|86|413|2100|
| ||a_n||dotH5 |11|105|712|4950|34424|
| Σ_k |k| |a_n(k)| |13|36|146|563|2414|

The first high coefficient h1=∇²curl P_H a_1 has ||h1||²=16949/64, by exact initial nonlinear full-shell computation in 41f5c6e98cd052c327d01f7d90ac950f5cdc0c8a, so 16<||h1||<17. All initial modes have |k|²≤3 and H_H(0)=0. Initial curl component Wiener upper bounds, computed by summing integer ceilings of each complex component magnitude at the common original denominator16, are [0,104,104]/16. Thus ||ω0||∞²≤169/2<353/4, also independently confirming the other audit's looser 353/4 bound.

A simple exact reproduction using the already archived original Fourier arithmetic, with no simulation:
```python
# Run in the directory containing original_axial_highorder_h1_exact.py
from original_axial_highorder_h1_exact import *
def csqrt(n):
    x=math.isqrt(n)
    return x+(x*x<n)
def ceiling_norm(a,j,high=False):
    d,m=a
    n=sum(k2(k)**j*sum(x*x for x in v) for k,v in m.items() if not high or k2(k)>4)
    return (csqrt(n)+d-1)//d
def wiener1(a):
    d,m=a
    return (sum(csqrt(k2(k)*sum(x*x for x in v)) for k,v in m.items())+d-1)//d
a=[initial()]
for n in range(1,5):
    N=projection(coeffsum([(*raw(a[i],a[n-1-i]),Q(1)) for i in range(n)]))
    a.append(scale(coeffsum([(*N,Q(1)),(*diffusion(a[n-1]),Q(1))]),Q(1,n)))
for c in a:
    verify(c)
    print(len(c[1]),c[0].bit_length(),ceiling_norm(c,3),ceiling_norm(c,3,True),ceiling_norm(c,5),wiener1(c))
d,m=a[0]
# Use original denominator16, since initial() reduces the common denominator.
assert 16%d==0
C=[0,0,0]
for k,v0 in m.items():
    v=[x*(16//d) for x in v0]
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        R=k[j]*v[2*l]-k[l]*v[2*j]
        I=k[j]*v[2*l+1]-k[l]*v[2*j+1]
        C[i]+=csqrt(R*R+I*I)
assert C==[0,104,104]
d,m=a[1]
assert Q(sum(k2(k)**3*sum(x*x for x in v) for k,v in m.items() if k2(k)>4),d*d)==Q(16949,64)
```
Original module path:
research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/original_axial_highorder_h1_exact.py

The initial eigenvalue lower bound of A_a is a/(a+||ω0||∞²)≥137/22729 using weaker independent initial bound. Hence the exact leading t² coefficient of F2_H is at least (137/22729)(16949/64)>0.

## Upgrade true local error to dotH5, preserving exact initial state

This higher norm bound is proved only on the first compact P4 slab, not assumed for future dynamics. It is necessary here to control true instantaneous viscous contribution to H_H′.

Each Fourier coordinate in a_n has |k_i|≤n+1 by induction from the full convolution and same-mode diffusion. Thus residual support |k_i|≤10 and |k|²≤300. Consequently ||r||dotH5 ≤300||r||dotH3<375000000 t⁴. On the period-normalized mean-zero torus use Σ_{k≠0}|k|^-4<64 as in the verified origin archive; then both ℓ1 velocity and ℓ1 differentiated velocity norms are ≤8||·||dotH3; all true and center fields are divergence free.

For the transport commutator,
[
 ||[Lambda^5,u·∇]e||_2
 le 40[||u||_{dot H^5}||
abla e||_{ell^1}
           +||
abla u||_{ell^1}||e||_{dot H^5}]
 le 320(||u||_{dot H^5}+||u||_{dot H^3})||e||_{dot H^5}.
]
Indeed ||p+q|^5−|q|^5|≤5|p|(|p|+|q|)^4≤40|p|(|p|^4+|q|^4), and the differentiated advected field contributes |q|. Principal advective term cancels under integration and Leray projection is orthogonal on the receiver. For e·∇v use |p+q|^5≤16(|p|^5+|q|^5):
[
 ||Lambda^5(e·∇v)||_2 le 16(sum|k||v_k|+8||v||_{dot H^6})||e||_{dot H^5}.
]
The polynomial bounds above, h=1/10000, and ||a_n||dotH6≤2(n+1)||a_n||dotH5 imply ||v||dotH5<12, ||v||dotH3<7, ||v||dotH6<23, Σ|k||v_k|<14. Under continuous bootstrap ||e||dotH5≤1, true u5<13,u3<8, and coefficient 320(13+8)+16(14+8·23)=9888<20000. Exact H5 error evolution, dropping numerical-error diffusion only for this upper estimate, gives
[
 rac{d}{dt}||e||_{dot H^5}le20000||e||_{dot H^5}+375000000 t^4 .
]
This holds wherever smooth, with norm regularization at zero. From e(0)=0, exp(20000h)≤exp(2)<8, hence
[
  ||e(t)||_{dot H^5}le600000000 t^5,quad
 0≤t≤h .
]
The upper bound is <1 at h, closing the bootstrap. Locally smooth solution from initial finite Fourier data and standard strong continuation on the verified prefix suffice, without assuming later regularity. Neither numerical error energy nor its diffusion is part of the original physical reserve.

The full error equation e_t=−Π(u·∇e+e·∇v)−νLe−r gives
[
 ||e_t||_{dot H^3}le2000||e||_{dot H^5}+1250000t^4,
]
because |p+q|³≤4(|p|³+|q|³), ||u||dotH3<8, ||v||dotH4<13 (same support times H3 ceiling), Σ|k||v_k|<14, and all Fourier ℓ1 first derivatives are bounded by 8 dotH3. The two nonlinear constants can be bounded by 512+472 and ν=1/1000, hence 2000 is conservative. This step controls the genuine full field time derivative, not a finite difference of coefficients.

## Strict rational stock and derivative margins

For positive t≤h, the native polynomial and verified anchored errors imply
[
 ||H_H/t-h1||_2 < 9/1000,qquad
 ||H_H'-h1||_2 < 18/1000 .
]
For the first, the sum is ≤86h+413h²+2100h³+274000h⁴<9/1000. For the second, ≤172h+1239h²+8400h³+2000·600000000h⁵+1250000h⁴<18/1000.
Likewise
[
 ||omega(t)||_infty<19/2,quad ||omega_t(t)||_infty<37
]
from ||ω0||∞<47/5, Σ_{n≥1}h^n Wiener1(a_n), and 8||e||dotH3, and for derivative the differentiated Wiener sum plus 8||e_t||dotH3. All these inequalities are exact rational comparisons.

Set λ=137/23241=a/(a+(19/2)^2). Then A_a≥λ I, A_a≤I and ||H_H/t||≥159/10. Directly:
[
  F2_H(t)/t^2 > (159/10)^2,137/23241.
]
To control orientation derivative use augmented N=(ω,√a)/√(|ω|²+a). Its unit-vector projector I−NNᵀ restricted to first three coordinates is A_a. Since N′⊥N, the symmetric operator N′Nᵀ+NN′ᵀ has norm |N′|, not twice that norm; restriction cannot increase it. Thus ||∂t A_a||op≤|ω_t|/√a≤10|ω_t|/7.

Differentiating the storage with its actual ω and true H_H′:
[
 rac{F2_H'}t =
 2int (H_H/t):A_a H_H' +
 tint (H_H/t):(partial_t A_a)(H_H/t).
]
The first term main 2∫h1:A_a h1≥2λ·16²>3 (70144>3·23241); its excess relative to replacing H_H/t,H_H′ by h1 is bounded in absolute value by 2[17(9/1000+18/1000)+(9/1000)(18/1000)]<1. The second term is bounded in absolute value by h(10/7)·37·18²<7/4. Consequently
[
  oxed{F2_H'(t)/t>1/4,qquad 0<t≤1/10000.}
]
This derives the first-slab positive sign from full NS, including pressure through Leray and true viscosity in e_t, and the actual changing orientation rather than a frozen tensor. Equality F2_H(0)=F2_H′(0)=0 is exact, so puncturing the slab is essential.

## Full 100 intervals and open link

The separate accepted spectral certificate T^L_{H←M}+T^L_{H←H}>0 for all 0<t≤1/100 implies actual u_H≠0 there, since u_H is its receiving factor. Hence because |k|>2 and A_a strictly positive on any smooth prefix, F2_H>0 throughout that entire punctured 100-interval history. No numerical correlation is involved in this logical implication. It does not imply F2_H′ remains positive beyond t=1/10000. Extending its derivative requires actual pointwise H5 error or an equivalent signed weak derivative certificate on later slabs; compact-prefix H3/∫H4 can certify certain cumulative quantities but not this pointwise derivative. The full uncentered F2 (and mixed high/low) may already be nonzero or have unrelated signs at t=0. Centered W F2 can have either sign even during this high-diagonal birth. No relation to a different NEMESIS initial field is inferred. This is one actual local orientation regeneration, not an unbounded same-history sequence or a proof of global regularity. No new J_E/A or ¾D3.

