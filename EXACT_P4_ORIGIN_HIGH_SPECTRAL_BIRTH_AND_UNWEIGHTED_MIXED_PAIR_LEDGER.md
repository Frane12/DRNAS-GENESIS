# Exact P4 origin spectral birth and unweighted mixed orientation ledger

**DOKAZANO:** original P4 initial high shell empty, selected low-mediated high s3 curvature input has exact positive slope 249/2 at t=0 (normalized periodic Fourier convention). Strict positivity for some initial t>0 follows, not yet certification of the entire specified [0,1/10000]. **OPEN:** matching actual full-orientation centered contribution and its global cumulative control. This is separate from the already archived inherited/Duhamel-refill reduction.

## Unweighted actual mixed pair dynamics

Use fixed dyadic partition including bottom shell |k|≤K0; T_n=∂^jP_nω, j=1,2. A=A_a(ω)=I−ωωᵀ/(|ω|²+a), a>0 fixed. ℒ=∂t+u·∇−νΔ. Then
[
 ℒT_n=F_n=partial^jP_n(Sω)+[u·∇,partial^jP_n]ω
]
(add ∂^jP_n'ω for a differentiable moving projection). For ordered C_nm=∫T_n·A T_m, no weights:
[
 C_{nm}'=int(F_n·AT_m+T_n·AF_m+T_n·ℒA T_m)
 -2νsum_lint[partial_lT_n·Apartial_lT_m+
 partial_lT_n·(partial_lA)T_m+T_n·(partial_lA)partial_lT_m],
]
where ℒA=DA[Sω]−νD²A[∇ω,∇ω]. This follows from full material product rule and integration by parts; sum of all ordered pairs is precisely full orientation storage derivative, with factor 2 on unordered cross pairs. For actual centered W, use A→WA, with ℒ(WA)=WℒA+AℒW−2ν∇W·∇A and exact W migration; no sign assumption. On smooth compact prefixes all required higher derivatives are finite, but no uniform future bound is used.

Previous weighted positive kernel w_max=1/[min(M,U0 K_max²)K_max^(2j+3)] has finite variation. Its inverse grows already on diagonal n=n: w_nn^-1=M K_n^(2j+3) eventually at fixed smooth time. Thus the obstruction to unweighting is not a finite mixed pair or a numerical index; it exists even before high-low cross. For K_l≪K_n, |C_ln|≤K_l^jK_n^j√(Z_l Z_n) with actual shell enstrophies; nonconstant A mixes scales, so no Fourier orthogonality implied. A weighted Schur series does not imply the raw critical series. Toy diagonal sequences would suffice to disprove this *inference* but are not actual NS histories.

## Exact origin calculation on native initial polynomials

Reference original initial() in
research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/original_axial_highorder_h1_exact.py.
Use low L: |k|≤1, M:1<|k|≤2, H:|k|>2. All twenty exact initial modes have |k|²≤3, so H is initially empty, not merely numerically small. For N_{p,q}=−Π[(u_p·∇)u_q], exact u_H=t a+O(t²) with a=P_H N(0). For selected s3 channel T=Re⟨Λ³u_H,Λ³(N_{L,M}+N_{L,H})⟩:
[
 T(0)=0,quad T'(0)=Relangle Lambda^3a,Lambda^3 N_{L,M}(0)angle =249/2.
]
The L,H contribution vanishes at first order. This strictly positive exact slope establishes an actual birth for sufficiently small t>0, not a negative-to-positive sign crossing or an isolated projection-weight artifact. Aggregate all nonlinear channels slope 17355776/65536, low-mediator LM 8159232/65536=249/2, M,L −4456448/65536, M,M +13652992/65536. Exact shell numerators:

| | k²=5 | k²=6 | k²=8 | k²=9 | k²=12 |
|---|---:|---:|---:|---:|---:|
| Total |4812800|11501568|294912|746496|0|
| L,M |4915200|3244032|0|0|0|
| M,L |−3276800|−1179648|0|0|0|
| M,M |3174400|9437184|294912|746496|0|

All denominators 16⁴. Conventions use coefficient-normalized periodic norm, not Euclidean volume factor. With an unnormalized torus norm multiply by volume; signs unchanged.

### Reproducible exact integer computation

All below integers remain far below 2^53; use BigInt or any exact-integer implementation if extending the input. Raw Fourier numerator denominator=16². For each k, multiply Leray numerator by |k|², then use |k|^6 pairing; denominator |k|^4 cancels leaving |k|².
```js
let A=new Map();
const add=(m,k,v)=>{k=k.join(",");let w=m.get(k)||[0,0,0,0,0,0];m.set(k,v.map((x,i)=>x+w[i]))}
for(let ax of [1,2])for(let m of [-1,0,1])for(let s of [-1,1]){
 let k=[m,0,0];k[ax]=s;
 let v=m==0?[16,0,0,0,0,0]:[-4,4*m,0,0,0,0];
 v[2*ax]=-m*s*v[0];v[2*ax+1]=-m*s*v[1];add(A,k,v)
}
for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1])
 add(A,[m,i,j],[0,2*m,0,-i,0,-j]);
const k2=k=>k.reduce((a,x)=>a+x*x,0),
 rows=[...A].map(([k,v])=>[k.split(",").map(Number),v]);
let N=new Map(),LM=new Map(),ML=new Map(),MM=new Map();
for(let [p,u] of rows)for(let [q,v] of rows){
 let k=p.map((x,i)=>x+q[i]);if(k2(k)<=4)continue;
 let rr=q.reduce((a,x,i)=>a+x*u[2*i],0),
 ii=q.reduce((a,x,i)=>a+x*u[2*i+1],0),
 out=v.map((x,i)=>i%2?ii*x-rr*v[i-1]:ii*x+rr*v[i+1]);
 add(N,k,out);
 if(k2(p)<=1 && k2(q)>1)add(LM,k,out);
 if(k2(p)>1&&k2(q)<=1)add(ML,k,out);
 if(k2(p)>1&&k2(q)>1)add(MM,k,out)
}
const proj=(k,v)=>{let n=k2(k),
 rr=k.reduce((a,x,i)=>a+x*v[2*i],0),
 ii=k.reduce((a,x,i)=>a+x*v[2*i+1],0);
 return v.map((x,i)=>n*x-k[Math.floor(i/2)]*(i%2?ii:rr))}
let sums={total:0,LM:0,ML:0,MM:0}, shell={};
for(let [key,v] of N){
 let k=key.split(",").map(Number),a=proj(k,v), n=k2(k),row={};
 for(let [name,M] of [["total",N],["LM",LM],["ML",ML],["MM",MM]]){
 let b=proj(k,M.get(key)||[0,0,0,0,0,0]),
 v=n*a.reduce((a,x,i)=>a+x*b[i],0);sums[name]+=v;row[name]=v;}
 shell[n]??={total:0,LM:0,ML:0,MM:0};
 for(let name in row)shell[n][name]+=row[name]
}
console.log(A.size,N.size,sums,16**4,shell);
```

## Validated full interval vs origin only

The independent earlier P4 audit reported interval index zero [0,1/10000] as the only undetermined interval of the first 100 spectral aggregate tests, because exact zero at t=0 was inside enclosure. One cannot infer strict positivity at all times on that closed interval (it is false at t=0) from positive slope alone. To certify true birth over (0,1/10000], factor t in exact rational channel polynomial and bound the residual error after same factoring. With exact initial center and residual O(t⁴) in sufficient H^s, local error O(t⁵) by original NS error equation and verified compact-prefix envelopes. The ongoing separate P4 audit must rigorously bound it; no claimed result here. No fabricated failing dyadic pair index.

For actual uncentered transverse high orientation with A_a>0, if ω_H(0)=0 and u_H=t a+O(t²), the diagonal high storage is t²∫∂²curl a·A_a(ω0)∂²curl a+O(t³), strictly positive leading coefficient. This is geometric high storage birth but not the selected low-mediated input itself. Actual centered W replaces that coefficient by a signed integral, not necessarily positive; true mixed high-low orientation may have O(t) terms. The exact pair law above preserves these and all pressure, advection, stretching and viscosity through true NS. No inference to cumulative signed alpha bound, and no new J_E/A or ¾D3.

