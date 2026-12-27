# Joint determinant curvature, record measure, and P≤0 handling

26 December 2026. One smooth unforced 3D Navier–Stokes trajectory on R³, ν>0. This is an exact signed differential and record-accounting result, not a uniform estimate of the open source. Preserve all prior source-only selectors, full J_E/A and ¾D3. Notation follows the relative orthogonal response audit: U=||u||², Z=||∇u||², A=||Lu||², B=||L^(3/2)u||², G=UA−Z², F=UB−ZA, ell=F/G, N=−𝓟(u·∇u), P=<N,Lu>, T=G_A=<N,L²u>. L=−Δ.

## 1. Common signed determinant, no preliminary separate source estimates

On the nondegenerate P>0 sector let D=FP and q=GT (here D is a *denominator*, not physical dissipation, and q is a scaled source, not a material separation). The true combined source T=ell P+<N,R> is used before any estimate. Then r=1−q/D and exactly

```
W=qD′−q′D,
r′=W/D²,
W′=qD″−q″D,
r″=(qD″−q″D)/D²−2(D′/D)r′.
```

The two q′D′ terms cancel *exactly* in W′. The three large terms in the previously derived r′ expression are correlated because they arise from the same signed determinant W, not three independent rates. Evaluate their common numerator before evaluating the cancellation loss. This formula avoids division by T or 1−r and remains valid at T=0, provided D≠0. It does NOT show W has any universal sign or smallness. At P=0 do not use the ratio.

Equivalent finite-interval identity (provided T,D>0 throughout):

```
r′/(1−r) = (log D − log q)′,
∫_s^t r′/(1−r) = log((1−r(s))/(1−r(t))).
```

This is exact signed telescoping with endpoints, but not a cumulative brake estimate when 1−r or D can vary without a lower or upper bound. In particular small relative curvature or positive r′ alone cannot imply bounded physical source integral. Use the undivided determinant formula across T=0 instead.

## 2. Derivatives for the full (not artificially clipped) NS field

Let Bcal(v,w)=−𝓟(v·∇w), so N=Bcal(u,u). On a smooth prefix put v=u_t=N−νLu, w=u_tt=N_t−νLv. Exactly

```
N_t = Bcal(v,u)+Bcal(u,v),
N_tt = Bcal(w,u)+2Bcal(v,v)+Bcal(u,w).
```

For M_j=<u,L^j u>, j=0,1,2,3 (so U,Z,A,B respectively), and P_j=<N,L^j u>, j=1,2 (P,T), use the full Leray projection and selfadjoint L:

```
M_j′=2<v,L^j u>,
M_j″=2<w,L^j u>+2<v,L^j v>,
P_j′=<N_t,L^j u>+<N,L^j v>,
P_j″=<N_tt,L^j u>+2<N_t,L^j v>+<N,L^j w>.
G″=U″A+2U′A′+UA″−2(Z′²+ZZ″),
F″=U″B+2U′B′+UB″−Z″A−2Z′A′−ZA″,
q′=G′T+GT′, q″=G″T+2G′T′+GT″,
D′=F′P+FP′, D″=F″P+2F′P′+FP″.
```

These derivatives use smooth evolution at a finite time, not an assumed uniform bound on C4 or higher moments. In a true finite Galerkin diagnostic every occurrence of Bcal must use the same fixed Galerkin map and the same projection convention; treating omitted generated modes as exact continuum dynamics is prohibited. Evaluation on a saved field is a numerical evaluation of these algebraic tangent identities, not an a priori continuum error bound. A finite difference of r is only a secant and a second finite difference only a curvature estimate, not the exact r″. On R³ use full pressure through 𝓟; no L∞ boundedness of 𝓟 assumed.

For actual unweighted T/A, the separate exact derivative
```
(T/A)′ = T′/A − 2(T/A)(T/A − νB/A)
```
preserves the full source but normalization contributes −2(T/A)^2 AND +2ν(B/A)(T/A); the first is not an extra physical dissipation and cannot be allocated as such.

## 3. P≤0 and arbitrary record episodes

For any compact smooth prefix M(t)=max_{s≤t} Z(s) is locally absolutely continuous, nondecreasing. At almost every t with M′>0, Z=M and M′=Z′=2(P−νA). A nonzero R³ field has A>0. Therefore P>νA>0 on the actual growing-record set and P≤0 contributes zero to the Stieltjes measure dM. This deduction does not divide by P. At any smooth nonzero P≤0 instant we have Z′≤−2νA<0. Record plateaux, inactive times and the too-large sufficient mask K>1 are **not** identical with the actual record measure: P≤0 must remain in any source integral over the full larger mask or physical time until its own sufficient estimate is proved. In this sector the exact undivided T=ell P+<N,R> remains valid; T_+≤(<N,R>)_+ when ell≥0, but this is not automatically integrable and is not a new closure.

For P>νA on {M′>0}, write η=(1−r)ell/m. The identity
```
(T/A) dt = (η/2) dlog M + νη (A/M)dt
```
holds when restricted to every measurable subset, including all genuine unresolved selectors simultaneously. No change-of-mask derivatives occur when it is a partition of the signed source, not storage. This holds for continuously unfavorable residence, arbitrary count of visits, nested intervals and incomplete last cycles, by integration of the same absolutely continuous measure on one original trajectory. It does not bound the complementary signed integral without a new estimate. Previously closed selectors (including the sharpened actual coefficient audit) must be assigned disjointly and retained.

The physically required next bound concerns this true common signed source or its original net ledger, not r′ separately, and no integration of these exact identities may count J_E/A or the ¾D3 reserve a second time. No mandatory turnover, monotonicity or global regularity asserted.
