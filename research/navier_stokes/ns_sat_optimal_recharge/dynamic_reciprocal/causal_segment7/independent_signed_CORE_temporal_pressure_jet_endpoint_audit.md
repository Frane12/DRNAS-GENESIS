# Independent signed CORE temporal compensation test
Pinned 36b525b78d8a06a0e6ccc2143fc8d0fddb6d4e1d. PASS, precise across-data scope. Exact original four-mode modal and compact localization previously audited8791782c... .

## Independent exact BigInt temporal convolution
Actual normalized Fourier coefficients u_n=i^n U_n, ω_n=i^(n+1)W_n, passive O_n with same phase. Recursions from actual Euler u_t and passive advection, all generated modes retained, n! absorbed Taylor convention. Reconstruction Uo_n=−k×O_n/|k|², Ur=U−Uo. Pressure source trace actual phase −i^n times ordered contraction, negative Hess multiplier then H_n phase i^n; ω tensor phase −i^n, negative contraction yields i^n times paired H,T sum. Hence at n=2 sign negative in final rational pairing. Script (replace final text(ans) with console.log(ans) in Node/browser):
```js

function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]], div=(a,n)=>Q(a[0],a[1]*BigInt(n)),str=a=>a[1]===1n?a[0].toString():a[0]+"/"+a[1];
const vzero=()=>[Q(0),Q(0),Q(0)], va=(a,b)=>a.map((x,i)=>add(x,b[i])),vs=(a,s)=>a.map(x=>mul(x,s)),dot=(a,b)=>a.reduce((z,x,i)=>add(z,mul(x,b[i])),Q(0)), cross=(a,b)=>[add(mul(a[1],b[2]),neg(mul(a[2],b[1]))),add(mul(a[2],b[0]),neg(mul(a[0],b[2]))),add(mul(a[0],b[1]),neg(mul(a[1],b[0])))],key=k=>k.join(","), plus=(a,b)=>a.map((x,i)=>x+b[i]), kq=k=>k.map(x=>Q(x)), k2=k=>k.reduce((a,x)=>a+x*x,0);
function put(M,k,v){let a=M.get(key(k));M.set(key(k),{k,v:a?va(a.v,v):v})}

const nz=v=>v.some(x=>x[0]!==0n), clean=M=>{for(let [k,e] of M)if(!nz(e.v))M.delete(k);return M;};
const scale=(v,q)=>vs(v,q), minus=(a,b)=>va(a,vs(b,Q(-1)));
function proj(k,v){let K=kq(k);if(!k2(k))return vzero();return minus(v,vs(K,div(dot(K,v),k2(k))));}
const a=Q(133n,125n), U=[new Map()], O=[], W=[];
let rows=[[[1,-1,0],[Q(2),Q(2),Q(4)].map(x=>mul(a,x))],[[1,-1,1],kq([-1,3,4])],[[1,0,0],kq([0,-1,-2])],[[0,1,0],kq([1,0,2])]];
for(let [k,v] of rows){put(U[0],k,v);put(U[0],k.map(x=>-x),v);}
function vort(M){let B=new Map();for(let {k,v} of M.values())put(B,k,cross(kq(k),v));return clean(B)}
W[0]=vort(U[0]);O[0]=W[0];
function conv(A,B,n){let R=new Map();for(let j=0;j<=n;j++)for(let m of A[j].values())for(let l of B[n-j].values())put(R,plus(m.k,l.k),vs(l.v,dot(m.v,kq(l.k))));return R;}
for(let n=0;n<2;n++){let T=conv(U,U,n),R=conv(U,O,n);U[n+1]=new Map();O[n+1]=new Map();for(let {k,v} of T.values())put(U[n+1],k,vs(proj(k,v),Q(-1,n+1)));for(let {k,v} of R.values())put(O[n+1],k,vs(v,Q(-1,n+1)));clean(U[n+1]);clean(O[n+1]);W[n+1]=vort(U[n+1]);}
let Uo=[],Ur=[];for(let n=0;n<3;n++){Uo[n]=new Map();Ur[n]=new Map();for(let {k,v} of O[n].values())if(k2(k))put(Uo[n],k,vs(cross(kq(k),v),Q(-1,k2(k))));for(let {k,v} of U[n].values())put(Ur[n],k,v);for(let {k,v} of Uo[n].values())put(Ur[n],k,vs(v,Q(-1)));clean(Uo[n]);clean(Ur[n]);}
function addS(M,k,s){M.set(key(k),add(M.get(key(k))||Q(0),s));}
function Hp(A,B,n){let R=new Map();for(let j=0;j<=n;j++)for(let m of A[j].values())for(let l of B[n-j].values()){let k=plus(m.k,l.k);if(k2(k))addS(R,k,div(mul(dot(m.v,kq(l.k)),dot(l.v,kq(m.k))),k2(k)));}return R;}
function Tp(n){let R=new Map();for(let j=0;j<=n;j++)for(let m of W[j].values())for(let l of W[n-j].values()){let k=plus(m.k,l.k);addS(R,k,mul(dot(kq(k),m.v),dot(kq(k),l.v)));}return R;}
function Cjet(A,B,n){let S=Q(0);for(let j=0;j<=n;j++){let H=Hp(A,B,j),T=Tp(n-j);for(let [k,v] of H){let nk=k.split(",").map(x=>-Number(x)),t=T.get(key(nk))||Q(0);S=add(S,mul(v,t));}}return n===2?neg(S):S;}
let ans={counts:[U.map(x=>x.size),O.map(x=>x.size),Ur.map(x=>x.size)],C:{}};
for(let [label,A,B] of [["full",U,U],["oo",Uo,Uo],["or",Uo,Ur],["ro",Ur,Uo],["rr",Ur,Ur]])ans.C[label]=[0,1,2].map(n=>str(Cjet(A,B,n)));
text(ans);

```
Exact reproduced:
U counts (8,22,80), O (8,24,80), Ur (0,22,80).
Full C0=−1011313264/703125, C1=0, C2=139638499780228261424/1201849365234375.
oo same C0, C1=0, C2=124039365099455761424/1201849365234375.
or=ro C0=C1=0,C2=2168837696/421875.
rr C0=C1=0,C2=5689783456/2109375.
All second coefficients positive and full exact sum, rr about2.32% of full. These are Taylor coefficients, actual second derivative twice C2. Thus original positive rr temporal term not canceled by opposite other derivatives at t² order; full pressure starts negative, subsequent positive curvature merely moves toward zero. At fixed short prefix of compact localized small-base-ε datum full matched z remains strictly negative, so actual θ=1_{z>0}=0, z_+=0 (both full), individual positive raw rr jerk excluded from clipped whole ledger. No sign assumed for reduced mixed −(1+κY)z if actual Y unknown.

## Actual compact temporal jet and small epsilon
Prior modulated compact cutoff parity exact, actual CZ multiplier modulation in normalized W^{m,p} on finite nonzero periodic modes: u_t, u_tt computed from full projection of divergence product, normalized L4 products/finite p boundedness, cutoff errors only taper. Target nonlinearities mean zero, multipliers continuous off zero, no assumed L∞. Passive jets similarly, pressure Hessian actual ∇²L^-1 and reconstructed gradients order-zero. Finite L transfers strict signs of actual rational t² coefficients, does not identify periodic trajectory as R³ or assume future high norms. Actual local smooth fixed compact datum and ν family short-time continuity valid.

Uniform small ε over fixed compact smooth physical time interval with Z lower: densities compact L1, bounded L∞. Uniform mass of sets ρ≤η tends0 by finite L1-net criterion: if ρ_n→ρ in L1 and η_n→0, ∫_{ρ_n≤η_n}ρ≤mass low ρ≤√η_n + exceptional ∫_{ρ>√η_n,ρ_n≤η_n}|ρ−ρ_n|/(1−√η_n), both→0; add L1 difference for ρ_n. Thus B/log(1/ε)→1 uniformly, ratio (b−C0)/Be bounded and tends1 in probability under ρdx; matched weight→ρ L1 and L2 by uniform L∞. Same compact family in ν via continuous dependence on fixed smooth prefix. No assumption ∫ρ|logρ| finite or uniform as t→T*.
Raw Pcal_H integral exact C_H′/Z from P0′=∫Pcal−2kP0 and P0=C_H/Z. Weighted Pcal leading contraction tends unweighted: terms with ω factor via density compactness and smooth bounds, gradient-only ∂ω H∂ω also because ∇ω=0 a.e. on ω=0 and strong L² compactness of gradients. Uniform compact argument by any converging sequence of fields/times and ε→0; use dominated bound on ratio, replace gradient/H by limits in L² and L∞ respectively, then dominated convergence away zeros, zero gradient on zero set. Extra actual dp,g,gradient v,Fisher terms uniformly bounded before Be division using |dp|≤Cρ, |∇dp|≤C(|ω||∇ω|+|ω|²)/Z, IF≤4A/Z, fixed smooth prefix. Be→∞ uniformly in eps→0, so extra terms tend0. This verifies limiting full raw linear jerk C_H′/Z, no clip by piece and no singular-prefix uniform claim.

## Whole exact signed endpoint net
Full reduced constant κ ledger independently verified5c10c6f8..., finite_shell7a16b... . Define N_IBP=whole actual RHS minus whole reaction LHS of (I+S0)_s. Then ∫N=I−I(0)+S0−S0(0) exact. At original parity t0 p=0,k=−νm,χ<1,ξ=0, S0=0, G1(χ)=0. Threshold1 exact I=G1(χ)+∫(χ−1)_+ ds, G1(x)=x−1−log x active, 0 otherwise. Positive variation log(UZ)≥record log L; therefore full ∫N≥G1(χ)+L with actual S0≥0, not just componentwise bound. Fix compact reference initial u0 and sufficiently small fixed positive final t_f with p_E(t_f)>0 from p′_E>0 and actual local smooth dynamics. As ν→0, νχ→p_E/c_E>0, so G1 diverges ∼ν^-1. Actual UZ strictly convex log on selected short interval: initial derivative −2ν(m+c), derivative of log derivative tends2p′_E>0 uniformly short, minimum t_min=Oν and loss Oν²; rise above initial product then every earlier value, so actual positive off-record recovery O=log(C0/C_min)=Oν². Exact I=G1+L+O. Subtract O gives A_rec−L=G1+S0 divergent across family, not a proof net source itself pressure-produced or persistent. Negative full z on whole interval by fixed negative Euler pressure and uniform small eps/ν, so actual clipped J wholly zero.

Fix physical U*,ν* across varying data via ũ=a u(bx,ab t), b=(ν*/ν)^2 U/U*, a=(ν*/ν)^3 U/U*. Then ν̃=aν/b=ν*, Ũ=a² b^-3 U=U*, c̃=b²c, p̃=ab p, χ,s,L,I invariant. Time T̃=T(ν/ν*)⁵(U*/U)²→0, initial Z̃=(ν*/ν)^4(U/U*)Z,Ã=(ν*/ν)^8(U/U*)³A diverge. For fixed numeric eps_phys use base eps=eps_phys/b³→0; diagnostics covariant, actual dynamic independent of regulator. Uniform fixed-prefix small eps pressure limit preserves full negative sign, S0≥0 any regulator, initial S0=0 by inactive ξ. High density ratio scales b⁴/a²=(ν*/ν)^2(U/U*)²→∞, output K̃/b~b^-1/5 for full linear cutoff, high source actual. No uniform individual fixed eps jerk beyond proven local limit. Thus no bound **only** on U*,ν*,eps_phys,T_cap for full signed net or A_rec−L across varying smooth data. Data-dependent initial higher norm C(u0,ν,T) still legitimate; no fixed-datum infinite repeated history or singularity demonstrated.

GLOBAL REGULARITY OPEN. J_E/A,¾D3 protected.
