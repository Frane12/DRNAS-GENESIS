# Independent full commutator derivatives and inherited-versus-regenerated triad refill

26 Dec 2026. **DOKAZANO** exact full spatial/temporal identities and necessary actual quartic-history refill price on smooth unforced 3D R³ NS prefixes. **OPEN** fixed-history uniform signed record deficit. Preserve original full J_E/A and ¾D3. Prior Duhamel audit c11f0ec76063f457a24eff5b4889c9b1b7414085, shell audit eeafd6f9925e74d6d959322ce905912aceef37bc, signed resolvent addendum 5bbffda00bed30ac10c7e6f0e24f286289f69c3b.

Use real L² pairing, L_op=−Δ, B(x,y)=−𝓟(x·∇y), D_x=x·∇, N=B(u,u), U=||u||²,Z=||∇u||²,A=||L_opu||², M=running max Z, K_rec=UA/M², c=Z/U, μ_M=M′/M. Smooth nonzero prefix; ν>0. Let w(t,L_op) be real even Fourier multiplier; time derivatives of its scalar symbol act only on w. All smooth calculations on compact subintervals with enough spatial derivatives, or smooth cutoff and limit; no uniform C4 assumed.

## 1. Complete signed commutator derivatives and nonlinear shared cancellation

For any real self-adjoint w commuting with solenoidal projection and D_z with divergence-free z, C_w(z)=[w,D_z] is self-adjoint (D_z skew). Exact energy transfer numerator:
```
S_w=<N,w u>=−<w u,D_u u>=−½<u,C_w(u)u>.
```
Write v=u_t=N−νL_opu, a=u_tt=N_t−νL_op v, N_t=B(v,u)+B(u,v), N_tt=B(a,u)+2B(v,v)+B(u,a). These contain actual full pressure via 𝓟; no replacement by raw convection in v or N_t. Differentiate:
```
S_w′=−<v,C_w(u)u>−½<u,C_w(v)u>−½<u,C_{w′}(u)u>.
S_w″=−<a,C_w(u)u>−<v,C_w(u)v>−2<v,C_w(v)u>−½<u,C_w(a)u>
      −2<v,C_{w′}(u)u>−<u,C_{w′}(v)u>−½<u,C_{w″}(u)u>.
```
Equivalent direct forms:
```
S_w′=<N_t,w u>+<N,w′u+w v>,
S_w″=<N_tt,w u>+2<N_t,w′u+w v>+<N,w″u+2w′v+w a>.
```
At fixed w the quartic nonlinear contribution to S_w′ combines
```
Q_w=<B(N,u),w u>+<B(u,N),w u>+<N,w N>
   =−½<u,C_w(N)u>−<N,C_w(u)u>.
```
Indeed <B(u,N),w u>=−<N,B(u,w u)>, while <N,wN>=<N,wB(u,u)>, and the combined commutator has actual minus sign. Thus the raw positive <N,wN> is not an independent production contribution to this signed derivative; it must remain coupled to transport. The viscous part is +ν[<L_opu,C_w(u)u>+½<u,C_w(L_opu)u>]; not automatically dissipative. Moving term −½<u,C_{w′}(u)u>. No separate dissipative credit. Normalized T_w=S_w/U satisfies T_w′=S_w′/U+2νcT_w and T_w″=S_w″/U+4νc S_w′/U+(2νc′+4ν²c²)T_w.

## 2. Rigorous adaptive record motion, including infinitely many reentries

On each compact smooth prefix Z∈C², M running max is Lipschitz. Let off-contact open set {Z<M} have countably many disjoint excursions (a_i,b_i). At an interior left endpoint a_i, Z′(a_i)=0 (record departure from local maximum); an excursion beginning at initial time has Z′(a_i)≤0. At its interior right endpoint b_i, Z′(b_i)≥0. The a.e. derivative M′=1_{Z=M}Z′, and termwise distributional differentiation is justified by summable off-excursion lengths and bounded Z′. The right-end atoms have summed mass ≤∑∫_{a_i}^{b_i}|Z″| (left derivative zero or ≤0). Consequently, on the interior prefix,
```
dM′=1_{Z=M} Z″dt+Σ_{interior b_i} Z′(b_i) δ_{b_i}.
```
No omitted Cantor contribution: obtained directly from M′=Z′−Σ1_{(a_i,b_i)}Z′ in L¹ and convergence of absolute boundary sums. Thus M′ is BV even across infinitely many record reentries on any compact smooth prefix; no uniform BV up to unknown singular time claimed.

For record resolvent R=M/U, x=λ/R, w=x/(1+x), H=w(1−w) as multiplier symbol, h=R′/R=μ_M+2νc is BV. w′=−hH, and exact Stieltjes derivative
```
d_t w′=−H dh+h²H(1−2w)dt.
```
Thus the S_w″ formula is a distributional measure formula with w″ interpreted as d_t w′; record reentry atom equals −Δh <N,H(L_op)u>, sign indefinite. The rest of the terms use a.e. w′ and smooth velocity derivatives. No dropping these atoms when integrating curvature. For smooth c,m multiplicative shell scales their moving first/second derivatives are ordinary on smooth prefixes; arbitrary sharp moving masks still require justified trace/BV or smooth regularization before limits.

## 3. Complete triad temporal law with exact signed weight difference

Unitary Fourier c_F=(2π)^−3/2, F=û, λ_k=|k|². Triad k=p+q:
C_kpq=−i(q·F_p)(conj F_k·Π_kF_q), d=ν(λ_k+λ_p+λ_q).
Because F_k solenoidal, Π_k may drop in this contraction only. Define actual quartic triad source Q_kpq as the sum of three terms replacing F_p, conj F_k, F_q respectively by Nhat_p, conj Nhat_k, Nhat_q. Then C′+dC=Q. For complete triads, interchange receiver/advected legs k,q with p→−p, reality F_−p=conj F_p and p·F_p=0 give antisymmetry of real transfer. Hence
```
S_w=(c_F/2) Re∫(w_k−w_q) C_kpq dp dk.
S_w′=(c_F/2) Re∫[(w_k′−w_q′)C+(w_k−w_q)(Q−dC)].
S_w″=(c_F/2) Re∫[(w_k″−w_q″)C+2(w_k′−w_q′)(Q−dC)
                  +(w_k−w_q)(Q′−dQ+d²C)].
```
Q′ includes actual N_t and u_t at each differentiated leg. Weight second derivative includes Stieltjes atoms as in section 2. These are commutator forms, no artificial absolute triple summation before the exact common signed weight.

Integrate true triad law from any one actual earlier time a:
```
C(s)=e^(−d(s−a)) C(a)+∫_a^s e^(−d(s−r)) Q(r) dr.
```
For any time-dependent weight f(s,k,p,q), e.g. w_k(s)−w_q(s), the signed integral over [a,b] is exactly
C(a)∫_a^b f(s)e^(−d(s−a))ds
+∫_a^b Q(r) [∫_r^b f(s)e^(−d(s−r))ds]dr.
For a last part [d₀,b] with d₀≥a, lower limit r in inner time integral becomes max(r,d₀). This is an exact Duhamel memory with no omitted motion term; equivalent integration by parts introduces f′ and endpoints explicitly. Do not assign favorable sign to Q, its memory, or individual phase. On compact positive-time smooth prefixes Fourier L¹ with sufficient weights justifies Fubini, else work at smooth cutoffs then limits.

## 4. New necessary signed quartic-history contribution to each late heat-window refill

Take actual late record b with Z_b=M_b, K_rec(b)≤K_*≥1; no lower energy assumption. R=c_b/2=M_b/(2U_b), H_R={λ≥R}. Previous exact high-tail Paley–Zygmund gives ||u_H(b)||²≥U_b/(4K*). Put
```
h_b=(νR)^−1 log(4√(K_*U₀/U_b)), d₀=b−h_b,
w_s(k)=1_{H_R}(k)e^(−2νλ(b−s)).
```
At d₀ full earlier field heat contribution ≤√U_b/(4√K*) in H, so exact signed squared-energy Duhamel yields
```
∫_{d₀}^b S_{w_s}(u(s)) ds
=½[||u_H(b)||²−||e^(−νL_op h_b)u_H(d₀)||²]≥3U_b/(32K*).
```
We now distinguish *inherited triads* from fully nonlinear quartic regeneration on that same stored trajectory, not different initializations. Choose an earlier actual anchor a=d₀−τ₀, and use complete triad Duhamel from a for each s≥d₀. The inherited cubic e^(−d(s−a))C(a) is exactly the transfer S_{w_s}(v(s)) of heat-propagated actual earlier field v(s)=e^(−νL_op(s−a))u(a). This is only an algebraic decomposition of actual u's cubic transfer, not a physical substitution with heat equation. The remaining signed transfer is
```
S_new(s)=S_{w_s}(u(s))−S_{w_s}(v(s))
       =(c_F/2) Re∫ (w_s(k)−w_s(q))∫_a^s e^(−d(s−r))Q_kpq(r) dr dp dk.
```
Pressure and all new interaction modes are retained in Q.

For τ=s−a≥τ₀, exact heat Fourier estimates:
```
||v||∞≤(8πντ)^−3/4 √U₀,
||∇v||₂≤(2eντ)^−1/2 √U₀,
||w_s v||₂≤e^(−ν R τ)√U₀.
```
Thus |S_{w_s}(v)|≤C0 U₀^(3/2)(ντ)^−5/4 e^(−νRτ), C0=(8π)^−3/4(2e)^−1/2. If νRτ₀≥1,
```
∫_{d₀}^b |S_{w_s}(v)| ds
 ≤ C0 U₀^(3/2) R^(1/4) e^(−νRτ₀)/ν.
```
Choose explicit positive
```
τ₀=(νR)^−1 max(1, log[64K_* C0 U₀^(3/2) R^(1/4)/(3ν U_b)]).
```
Then inherited heat-triad contribution in magnitude ≤3U_b/(64K*), and the signed new-quartic contribution is REQUIRED:
```
∫_{d₀}^b S_new(s) ds ≥ 3U_b/(64K*).
```
After normalization by U_b this is a fixed positive lower price per late heat-window refill. This is not a claim that Q itself stays positive; full signed weighted triad history is constrained. All fields are from the same real NS history. As M_b→∞, both h_b and τ₀→0 even if U_b↓0: substitute R=M_b/(2U_b) and use bounded U_b log(1/U_b) on (0,U₀]. Hence a>0 for all sufficiently late records approaching hypothetical finite T*>0.

For disjoint receiving ownership, use finite receiving band B_b={c_b/2≤λ≤4K_*c_b} which has mass≥U_b/(8K*), h_b=(νR)^−1 log√(32K_*U₀/U_b). Then positive heat-transfer lower 3U_b/(64K*), choose τ₀ log denominator with 128K_* instead of 64K_* and obtain signed new history lower 3U_b/(128K*). At successive full record M growth factors 32K*, c grows at least that much, so receiving bands disjoint even if time windows overlap. This is exact classification by final receiving band; do not identify their quartic source sums with independent consumption of the same intermediate N action. Mediator and generated outputs remain shared in each full signed triad identity. Summation over distinct receiving bands is not an already proved finite upper budget for Q.

## 5. Scope

This provides a new necessary temporal compatibility of late record refills: they cannot arise merely from heat survival of earlier inherited complex triads; the actual full nonlinear quartic transfer history must create the signed amount above during a shrinking past interval. It is not a new positive-viscosity square and no global regularity claim. Neither signed quartic lower requirement nor shared commutator derivative by itself excludes infinitely many such regenerations with existing finite weighted energy/gradient clocks. The missing uniform D_def lower margin remains open, including all actual off-record mask contributions. Full J_E/A and reserve ¾D3 remain intact.
