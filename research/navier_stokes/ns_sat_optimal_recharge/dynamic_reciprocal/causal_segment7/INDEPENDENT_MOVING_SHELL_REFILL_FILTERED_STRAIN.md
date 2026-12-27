# Independent moving spectral shell depletion/refill and signed filtered strain audit

26 Dec 2026. **DOKAZANO** exact identities and conditional lower refill costs on true smooth NS prefixes. **OPEN** full-history uniform record deficit margin. Preserve full J_E/A and ¾D3. Uses independent c11f0ec76063f457a24eff5b4889c9b1b7414085, 30fb344274a895a9abb3283e704f87a2f6a66858 and original source-only partition.

Notation: L_op=−Δ, λ=|k|², F=û, N=−𝓟(u·∇u), U=||u||²,Z=||∇u||²,A=||L_opu||², B=||∇L_opu||²; c=Z/U,m=A/Z,γ=c/m,Δ=m−c,V=B/A−m,j=J_E/A=V+Δ²/m,n=g−νc(3−γ),g=GA/A,p=P/Z, μ=Z′/Z, M=running max Z, μ_M=M′/M, ζ=Z/M, K_rec=UA/M². ν>0. ρ=|F|²/U. Use real even Fourier multipliers, so filtered velocity remains real and solenoidal. All on smooth nonzero prefixes (zero solution separate).

## 1. Complete disjoint energy ownership and exact edge balance

By spectral Cauchy c≤m. Set b₁=c/2,b₂=c,b₃=m, and smooth monotone cutoff χ_i(t,λ)=φ(λ/b_i(t)), 0≤φ≤1, φ nondecreasing, equals 0 near zero and 1 above a finite positive threshold. Define four weights
```
w0=1−χ1, w1=χ1−χ2, w2=χ2−χ3, w3=χ3.
```
These are nonnegative, ∑w_i=1, no singular division by m−c; if m=c, w2=0 exactly. For sharp masks φ=1_{ratio≥1}, four mutually disjoint intervals [0,c/2),[c/2,c),[c,m),[m,∞) with explicit half-open ownership. For smooth masks, energy-density ownership is complete without disjoint Fourier supports; every λ has total owner weight one, no overlapping energy charge. Write W_i=w_i(L_op), E_i=<u,W_i u>/U=∫w_iρ. IMPORTANT: for smooth weights E_i is NOT ||W_i u||²/U; the correct norm is ||sqrt(W_i)u||²/U.

Using U′=−2νZ and exact normalized energy law,
```
E_i′=2 T_i−2ν Cov_ρ(w_i,λ)+∫w_i′ρ,
T_i=<N,W_i u>/U.
```
Cov=∫w_i λρ−c E_i may have either sign for a middle shell; all sum to zero. Exact nonlinear edge with full mediator k is
```
J_ij^(k)=−<W_i u,(W_k u·∇)W_j u>/U;
J_ij=Σ_k J_ij^(k)=−<W_i u,(u·∇)W_j u>/U;
T_i=Σ_j J_ij.
```
Divergence-free mediator W_k u and integration by parts imply J_ij^(k)=−J_ji^(k), for each k, J_ii^(k)=0. Projection in N drops only against solenoidal W_i u. No omission of pressure in subsequent dynamics. At full triad level expansion ∑_{i,j,k} w_i(leg1)w_j(leg2)w_k(mediator)=1; no interaction duplicated by smooth ownership.

Motion term across boundary i:
```
χ_i′=−(b_i′/b_i)(λ/b_i)φ′(λ/b_i),
B_i=(∫(λ/b_i) φ′(λ/b_i)ρ)≥0.
```
Let U_i(t)=∫χ_iρ=Σ_{j≥i}E_j. By summing actual shells first,
```
U_i′=2 Q_i−2ν Cov_ρ(χ_i,λ)−(b_i′/b_i)B_i,
Q_i=Σ_{j≥i,k<i}J_jk.
```
Only edges that cross this cut survive; covariance nonnegative by monotonicity of χ. b₁′/b₁=b₂′/b₂=c′/c; b₃′/b₃=m′/m. Neither is assumed positive; real moving boundary terms can feed or remove shell storage and are not physical dissipation. Summing all E_i leaves exactly zero nonlinear, covariance and boundary totals. On time pieces with sharp masks use coarea trace only when justified, otherwise smooth cutoff and joint limit; do not assume arbitrary repeated moving thresholds have individually integrable boundary traces.

**Bypass audit:** a J_30 edge crosses all three cumulative cuts, but it is one interaction. Do not sum absolute cut costs as independent physical prices. For fixed real weights q_i,
Σ_i q_i T_i=Σ_{i>j}(q_i−q_j)J_ij.
Equivalently if q_i−q_{i−1}=α_i, weighted cuts Σα_i Q_i give coefficient Σ_{j<r≤i}α_r for edge J_ij. If α≥0 and Σα≤1, these coefficients lie in [0,1] and never represent multiple copies of a transfer. If q varies, derivative of weighted E includes q_i′ E_i (additional real boundary term). Total positive variation of actual net shell transfers is Σ_i (Σ_j J_ij)_+≤Σ_{i<j}|J_ij| by total antisymmetry, not independent lower costs for each crossed boundary.

## 2. Genuine heat-corrected refill, fixed final mask

For any interval [a,b], let w_f=w_i(b,λ) fixed. A change E_i(b)−E_i(a) may include mask movement and energy normalization. Compare actual kinetic amplitude using sqrt(w_f)F at BOTH endpoints. The same final-mask initial energy differs from initial-shell energy by ∫(w_f−w_i(a,λ))|F_a|²; never drop it. With radial amplitude a_k=|F_k|, b_k=Re((F/a_k)* Nhat) where a_k>0 and b=0 on the zero set (a_k AC, a_k′=0 a.e. there), exact signed amplitude Duhamel:
```
sqrt(w_f) a_k(b)=e^(−νλ(b−a))sqrt(w_f)a_k(a)
  +∫_a^b e^(−νλ(b−s)) sqrt(w_f)b_k(s) ds.
```
Define actual refill gap
```
D_f=[ ||sqrt(W_f) u_b||₂ − ||e^(−νL_op(b−a)) sqrt(W_f)u_a||₂ ]_+.
```
No imposed decline. If support of w_f lies in λ≥R₀>0, Minkowski and Cauchy yield
```
∫_a^b∫ w_f b_k² dk ds ≥ D_f² /∫_a^b e^(−2νR₀(b−s))ds ≥ 2νR₀ D_f².
```
For low shell R₀=0 denominator exactly b−a. Weighted by M(s)^−2 lower bound divides RHS by M(b)². This is actual nonnegative action in existing shared amplitude budget, not extra dissipation. The associated signed heat energy law is exact:
```
2∫_a^b∫ w_f e^(−2νλ(b−s)) a_k b_k dk ds
=||sqrt(W_f)u_b||²−||e^(−νL_op(b−a))sqrt(W_f)u_a||².
```
The sign is positive for true D_f>0; no absolute split before signed integration. Neither change in normalized E_i alone nor movement of b_i alone implies physical refill. For multiple final masks on overlapping time windows, cumulative ownership is legitimate only when ∑_{active windows}w_f(t,k)≤1 (or time windows disjoint); otherwise use actual overlap weighting, not duplicate original action. Prior finite disjoint receiving-band construction gives one exact such assignment. Existing weighted lower heat-window costs can still form summable geometric series; no harmonic closure.

## 3. Net refill and signed/positive spectral transfer

For each cumulative cut define corrected normalized storage
```
U_i^corr(t)=U_i(t)+∫₀ᵗ (b_i′/b_i) B_i.
(U_i^corr)′=2Q_i−2ν Cov_ρ(χ_i,λ).
```
Since covariance≥0, positive variation satisfies TV_+(U_i^corr)≤2∫(Q_i)_+, valid without any monotonicity of b_i or Q_i. For an individual middle shell covariance may be signed; both actual covariance and boundary terms must be included in the corrected storage to obtain exactly its transfer derivative. This does not control positive variation by a previously available energy price.

For general monotone smooth w(λ) with w(0)=0,w(∞)=1, use layer cake w(λ)=∫_0^∞ ∂r w(r) 1_{λ≥r}dr and Fubini to obtain the exact signed relation
T_w=∫_0^∞ ∂r w(r) T_{≥r} dr.
The weights are nonnegative and total one; (T_w)_+≤∫∂r w(r)(T_{≥r})_+ (NOT reverse). Positive shell refills may cancel across other cuts; do not infer a lower bound for T_w by summing their positive parts. On w=λ/(R+λ) with R=M/U nondecreasing, exact normalized moving law prior:
F_w′=2T_w−2νCov(w,λ)−(μ_M+2νc)H.
H≥0,Cov≥0 imply TV_+(F_w)≤2∫(T_w)_+=2F_+. More generally correcting boundary as above makes sense for nonmonotone R. This is a true relation, not the desired upper bound on F_+. A heat-corrected D_f is a different observable, not interchangeable with TV_+(F_w). Both derived from actual signed accounts.

## 4. Exact filtered-strain source: full physics without pressure loss

Let D=u·∇, skew adjoint in the real energy pairing. For fixed t, w(L_op) real self-adjoint commuting with ∇,
```
T_w=−<w(L_op)u,D u>/U=−<u,[w(L_op),D]u>/(2U).
```
For w=L_op/(R+L_op)=I−R(R+L_op)^−1, R=R(t)>0 treated as frozen in this spatial commutator,
[w,D]=R(R+L_op)^−1[L_op,D](R+L_op)^−1.
Set v=(R+L_op)^−1u (divergence free). Then
```
<v,[L_op,D]v>=2<L_op v,Dv>
 =2Σ_a∫ ∂_a v·[(∂_a u·∇)v].
T_w = −(R/U)∫ S(u):[(∇v)^T∇v].
```
The transport ∫D|∂_a v|²/2 vanishes exactly. The antisymmetric part of ∇u drops against the symmetric gradient Gram. This is a genuine filtered nonlocal strain transfer, sign indefinite. Pressure projection cancels only in the instantaneous solenoidal pairing; S and v evolve by full NS. Using ∥S∥₂≤√Z, ∥∇v∥₂²≤U/(4R), ∥D²v∥₂≤√U and Sobolev interpolation yields only |T_w|≲√Z R^(3/4), not a known integrable bound as R=M/U grows. Centered v=(u−d)/(R+c), d=(L_op−c)(R+L_op)^−1u, obeys ||∇d||²≤J_E/R². This gives descriptive strain-correlation estimates (cross and defect terms), not a new consumable square; cannot absorb same J_E again. Existing finite clocks do not furnish required cumulative filtered-strain remainder.

## 5. Full signed connection to actual deficit, retaining all masks

Prior exact polynomial division of resolvent, now substitute p=μ/2+νm, g=n+νc(3−γ), K_rec=ζ²m/c:
```
T_w=[ζ(1+2ζ) μ/2 − K_rec n
       +ν(mζ(1−ζ)+ζ²c)]/(1+ζ)^2 + E_res,
E_res=<N,L_op(L_op−c)^2(R+L_op)^−1u>/[U(R+c)^2].
```
This holds at ALL times with R=M/U, not merely records. On Ω={K_rec>1}, solving for n is safe:
```
n=ζ(1+2ζ)μ/(2K_rec)
  +ν[mζ(1−ζ)+ζ²c]/K_rec
  +(1+ζ)^2(E_res−T_w)/K_rec.
```
Actual D_def=L−∫_R n where R here is original unresolved Ω\C time mask, not the spectral scale. D_def′=μ_M−1_R n everywhere a.e. On growing-record part of that unresolved mask, ζ=1, μ=μ_M, K=K_rec=m/c:
```
D_def′=(1−3/(2K))μ_M+(4/K)T_w−ν c/K−(4/K)E_res.
```
Off record use full formula (μ may decrease), on C or outside Ω D_def′=μ_M. The sign of E_res is not known, weights 4/K variable and potentially correlated with T_w; replacing signed T_w by (T_w)_+ would be invalid for lower D_def. Likewise one cannot infer a signed weighted lower just from unweighted ∫T_w≥L/(2(1+K*)²)−1/4 unless negative part or full covariance accounted for. The actual weighted joint identity is exact before estimates; no universal cumulative lower margin established.



## 6. Shared signed primitive upper/lower, favorable record-sector identity

For w=λ/(R+λ), R=M/U, let F(t)=∫₀ᵗ T_w (signed primitive, not positive variation F_+ = ∫(T_w)_+). Write F_w=∫wρ, H=∫w(1−w)ρ, D_w=Cov_ρ(w,λ)=c−(R+c)F_w, as xw=x−w. H≤F_w, H≤1/4, F_w≤1/2 by Jensen and Eρx=ζ≤1. Therefore
```
0≤D_w+cH≤c−RF_w≤c.
F(t)=½(F_w(t)−F_w(0))+ν∫(D_w+cH)+½∫μ_M H
    ≤1/4+L/8+(1/2)log(U₀/U(t)).
```
Full-history lower F≥L/[2(1+K*)²]−1/4 if actual record K_rec≤K*. With positive limiting energy, this is a genuine two-sided comparability of signed F and L. No analogous upper of F_+ follows. No energy-floor claim for general initial data.

There is also a lower pointwise relation. Using w=x/(1+x),
```
D_w+cH=R[ζ−Eρ(w+ζw²)].
```
f_ζ(x)=w(x)+ζw(x)² is concave on x≥0 for 0≤ζ≤1: f_ζ″=[2(ζ−1)−(2+4ζ)x]/(1+x)^4≤0. Jensen at Eρx=ζ gives
```
D_w+cH≥R ζ²/(1+ζ)²=c ζ/(1+ζ)².
```
In particular ≥c/4 on true records. At ζ=1, use the tangent f_1(1)+f_1′(1)(x−1)=1/4+x/2 and Eρx=1:
```
4(D_w+cH)/c−1 = Eρ[(x−1)²(2x+1)/(1+x)²]≥0.
```
This is an exact weighted spectral spread, not a separately available dissipative budget.

On actual R_time∩growing-record sector (R_time denotes unspent Ω\C, not frequency scale), substitute the full moving-band law in prior D_def′:
```
D_def′ = [1−3/(2K)+2H/K] μ_M
         +(2/K) F_w′
         +(ν/K)[4(D_w+cH)−c]
         −(4/K) E_res.
```
Both first and third terms are nonnegative on this sector:
```
β(K)=1−3/(2K)+2/[K(1+K)^2]
     =(K−1)(2K²+3K−1)/[2K(K+1)^2]≥(K−1)/(2K),
```
by K≥1 and Jensen H≥(1+K)^−2. Strict K>1 gives positive β but no proof of divergent cumulative β μ_M; K−1 could tend to zero. The weighted derivative must remain
(2/K)F_w′=(2F_w/K)′+2 F_w K′/K².
On actual mask integrate this expression with its indicator, retaining endpoint changes; if finite unions of intervals use exact sum of endpoint terms, if arbitrary mask no BV or summability of jumps assumed. Never replace by unmasked endpoint telescope. Off record retain the full ζ formula from section 5; on previously paid C and outside Ω use original D_def derivative, not this selector.

Important consistency check: E_res=T_φ/4 with φ(x)=x(x−1)²/(1+x)=x²−3x+4w(x), T_φ=<N,φ(L_op/c)u>/U at records. F_φ=∫φρ=K−3+4F_w on records. Exact filtered energy derivative with moving c gives T_φ=½F_φ′+ν Cov(φ,λ)+(c′/c)E[xφ′]/2. Differentiating on record support a.e., the piece −T_φ/K cancels (2/K)F_w′ exactly to −K′/(2K). Indeed the original log-K equation already enforces D_def′=−νj−K′/(2K) on actual R_time∩record. Therefore rediscovering this derivative cancellation is NOT independent new closure: genuine control of the remaining joint source/mask transfers is required. The favorable coefficients above cannot be detached from E_res or spent as additional j.

**Status:** exact moving-shell accounting, actual refill price and resolvent strain feedback derived with all mediator and boundary terms. Existing protected J_E/A remains whole, reserve ¾D3 untouched. Uniform signed record deficit remains open. Numerical finite refill signs or source positivity do not prove global regularity.
