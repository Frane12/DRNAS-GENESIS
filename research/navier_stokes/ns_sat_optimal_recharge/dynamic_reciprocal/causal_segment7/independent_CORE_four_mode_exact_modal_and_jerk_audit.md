# Independent CORE four-mode regenerated pressure/jerk witness
Pinned 7d1896a72096b72ab31a7e22c284e63e0fed7c6a. PASS in precise finite varying-data scope.
 
## Exact finite modal replay
I independently implemented ordered convolution with exact reduced BigInt fractions, using actual Fourier phases (u=a real even, ω=iB odd sequence, q real even, v1=iV odd sequence). For trace source actual velocities i^h W, Fourier Q(k)=(-1)^(h+1) Σ(W_m·n)(W_n·m). Actual ω-tensor contraction T(k)=−Σ(k·B_m)(k·B_n). H multiplier −k⊗k/k² and negative contraction give C=ΣQ(k)T(−k)/k². Reproducible script (JS console):
```js

function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]], div=(a,n)=>Q(a[0],a[1]*BigInt(n)),str=a=>a[1]===1n?a[0].toString():a[0]+"/"+a[1];
const vzero=()=>[Q(0),Q(0),Q(0)], va=(a,b)=>a.map((x,i)=>add(x,b[i])),vs=(a,s)=>a.map(x=>mul(x,s)),dot=(a,b)=>a.reduce((z,x,i)=>add(z,mul(x,b[i])),Q(0)), cross=(a,b)=>[add(mul(a[1],b[2]),neg(mul(a[2],b[1]))),add(mul(a[2],b[0]),neg(mul(a[0],b[2]))),add(mul(a[0],b[1]),neg(mul(a[1],b[0])))],key=k=>k.join(","), plus=(a,b)=>a.map((x,i)=>x+b[i]), kq=k=>k.map(x=>Q(x)), k2=k=>k.reduce((a,x)=>a+x*x,0);
function put(M,k,v){let a=M.get(key(k));M.set(key(k),{k,v:a?va(a.v,v):v})}
function calc(alpha){let U=new Map();let rows=[[[1,-1,0],[2*alpha,2*alpha,4*alpha]],[[1,-1,1],[-1,3,4]],[[1,0,0],[0,-1,-2]],[[0,1,0],[1,0,2]]];for(let [k,v] of rows){put(U,k,kq(v));put(U,k.map(x=>-x),kq(v));}let B=new Map();for(let {k,v} of U.values())put(B,k,cross(kq(k),v));
let qm=new Map();for(let m of B.values())for(let n of U.values())put(qm,plus(m.k,n.k),vs(n.v,neg(dot(m.v,kq(n.k)))));
let V=new Map();for(let {k,v} of qm.values())if(k2(k))put(V,k,cross(kq(k),v).map(x=>div(x,k2(k))));
let T=new Map();for(let m of B.values())for(let n of B.values()){let k=plus(m.k,n.k),t=neg(mul(dot(kq(k),m.v),dot(kq(k),n.v)));T.set(key(k),add(T.get(key(k))||Q(0),t));}
function C(W,h){let s=Q(0);for(let m of W.values())for(let n of W.values()){let k=plus(m.k,n.k);if(!k2(k))continue;let t=T.get(key(k.map(x=>-x)))||Q(0);let q=div(mul(mul(dot(m.v,kq(n.k)),dot(n.v,kq(m.k))),t),k2(k));s=add(s,h===0?neg(q):q);}return s;}
function norm(M,p){let s=Q(0);for(let {k,v} of M.values())s=add(s,mul(dot(v,v),Q(k2(k)**p)));return s;}
return {U:str(norm(U,0)),Z:str(norm(U,1)),A:str(norm(U,2)),q2:str(norm(qm,0)),C0:str(C(U,0)),Crr:str(C(V,1))};}

for (const a of [0,1,-1,2,-2,3,-3,4,-4]) console.log(a,calc(a));
```
Exact results (± same):
|alpha|U|Z|A|q²|Cfull|Crr|
|---|---|---|---|---|---|---|
|0|72|176|488|424|−176|−2464/9|
|±1|120|272|680|1320|−58096/45|317344/135|
|±2|264|560|1256|4008|−208624/45|1380256/135|
|±3|504|1040|2216|8488|−51056/5|1050592/45|
|±4|840|1712|3560|14760|−810736/45|5631904/135|
All quantities polynomial in α, maximum degree 6 for Crr (q quadratic in original u, V linear in q, pressure quadratic V and ω tensor quadratic), ≤4 for full pressure and norms. Nine distinct rational evaluations establish exact listed quadratic polynomials:
U=72+48α²,Z=176+96α²,A=488+192α²,q²=424+896α²,Cfull=−176−50176α²/45,Crr=−2464/9+354304α²/135. P′_Euler=q²+Cfull=248−9856α²/45, vanishes at α²=1395/1232. Choose rational α arbitrarily near root from below, Crr positive bounded away from 0, p′=P′/Z arbitrarily small positive. Even u gives odd ω, even q=(ω·∇)u, P=Cp=0 at t0. Euler D_t q=−H_pω verified earlier; P′ exact.
 
## Actual compact localization, entropy and full short-time regeneration
Prior periodic 2D3C donor counterexample cannot give rr pressure: vertical ω passive exactly, ωr horizontal and z-independent, reconstruction ur vertical, Ar rank-one nilpotent, tr Ar²=0, Hrr=0. This preserves earlier limitation.
 
Even compact cutoff c_L times odd periodic vector potential gives actual even smooth compact solenoidal u_L=curl(c_L a_per), exact P=Cp=0. Plateau side integer periods, taper width sqrt L, relative taper volume→0; derivatives fixed finite for chosen α. Actual q_L agrees q_per on plateau and normalized Lp difference to c_L q_per→0 for every finite p. q_per mean zero from div ω and integral advection. ∇B (degree-zero CZ) bounded finite Lp; for each nonzero carrier k, Plancherel difference m(D)[c_L e^{ikx}]−c_L m(k)e^{ikx}, normalized by sqrt V_L, tends0 by continuity at k and concentration of c_L transform (||∇c_L||²/V_L→0). Finite sum, and interpolation of normalized L² convergence with bounded higher finite Lp gives normalized L4. Thus tr(∇v1_L)² converges normalized L² to c_L² true periodic source, whose mean zero follows div-free v1. Apply same bounded multiplier argument to Hess L^-1 and actual difference, obtains full nonlocal pressure H1 and full H_p initial convergence; contract with actual ω tensors bounded normalized L². No assuming pressure confined to plateau. Choose one large finite L preserving small positive actual p′ and positive Crr/Z; freeze actual compact R³ datum. Uniform short-time smooth Euler/NS on ν∈[0,ν0] via local H^m estimate at sufficiently high m (actual smooth compact initial data), no future high norm.
 
As eps→0 for fixed compact even datum, B=log(1/eps)+∫ρ log(ρ+eps), latter bounded, Be~log(1/eps), actual matched ρ(b−C0)/Be→ρ in L1,L2 by bounded compact density and ρ log ρ extension at zero. Then matched C_high initially tends Crr/Z. At inviscid t0 x=Cp/Be=0, x′=Cp′/Be. Differentiate Cp with p0=0: common log(1/eps) term exactly cancels ∫j_t=p′. Remaining ∫log(ρ+eps) j_t−p′∫ρlog(ρ+eps)+∫ρ_t j/(ρ+eps) bounded uniformly in eps, because j_t compact and |j_t|≤C|ω0| (actual q_t bounded, ω_t compact at t0), |j|≤Cρ, actual ρ_t compact smooth. Thus x′→0. Choose α,L first making p′ small relative actual Crr; then eps small making x′ also small. D_geo/t²→(p′+x′)²+x′², arbitrarily small positive or zero versus Crr. For fixed chosen data and eps use actual small positive ν, xν(0)=Oν, derivative continuous, no uniform eps limit along later times.
 
Exact fixed-viscosity scaling u_b=b u(bx,b²t), U_b=b^-1U,Z_b=bZ,ρ_b=b³ρ,c_b=b²c,Hrr,b=b⁴Hrr. High spatial density threshold corresponds ρ>a0 b^-2 Z. Larger linear low output K∼c^.4 becomes K_b/b=b^-.2K; smaller actual jerk K⁵∼Z²/M also tends zero in base units K_b/b=b^-.8K. Choose physical numeric eps fixed, base eps=eps_phys/b³, same entropy exactly. For fixed compact base datum, increasing finite b yields high-density initially full matched contraction, low Fourier H1 projection tends0 in L² by dominated Fourier convergence (no positive frequency floor). Choose b avoiding any positive-measure level density threshold atoms (at most countable in compact support). Actual smooth time and ν→0 then mask contraction convergence by strong L² and bounded density/H high norms plus fixed eps, not arbitrary future scaling. These distinct cutoff choices each yield true positive high coefficient for sufficiently large b. No masked stock differentiated, so no spatial mask derivative claimed paid; if doing so later, actual boundary return mandatory.
 
ωr0=0, full forced PDE gives ωr=t q0+O(t²) in high H^m uniformly small ν at fixed short reference, ∇ur=t∇v1+O(t²), Hrr=t² H1+O(t³), ∂tHrr=2tH1+O(t²). Actual time-dependent Fourier high cutoff derivative contributes O(t²) (local K′/K bounded, including max cutoff locally Lipschitz a.e.), material transport/diffusion contributes O(t²). Full jerk Jraw pressure piece exact from prior audited J: weighted P_H plus dp,g,Fisher/mean terms. Leading derivative −ω·∂tHω/Z gives 2t C_high; all other H,∇H,dp,P0 terms O(t²) at fixed eps and smooth actual norms. Spatial source mask only applied inside complete actual integrands; global P0 and dp retained, Fisher −νP0IF may partition its integrand, no recomputation by mask. Thus actual zraw_rr,high=t²(C_high+o1), Jraw_rr,high=2t(C_high+o1), uniformly as t,ν→0 after fixed choices. This is true new pressure from original ωr zero, not freely assigned late source.
 
Choose fixed small interval [δ,2δ], then one strictly positive ν≪δ with actual p(t)=p′_E t+O(t²+νt), xν=x′_E t+O(t²+ν), Dgeo small quadratic coefficient. Positive zraw_rr,high≥M Dgeo for any prescribed finite factor via prior α and eps choices with strict margins; normalized J_e/(Dgeo/(2ν²c²))=Jraw/(2νc Dgeo) can be arbitrarily large, units correct. Full pressure or whole J ledger may have opposing other terms, not asserted one sign.
 
Actual true product record: log(UZ)'=2[p−ν(m+c)], at t0 negative, second derivative initially positive by p′_E>0 and ν small, remains strict short interval (actual smooth finite derivatives). Thus strictly convex first interval, initial decline then increasing; log(U(t)Z(t)/(U0Z0))=p′_E t²+O(t³+νt)>0 for t≥δ by ν sufficiently small relative δ and p′ margin. Every t in [δ,2δ] then exceeds entire earlier prefix and χ>1, no historical reset. Standard NS scaling preserves record ratio exactly. Finite varying α,L,b,ν and horizon choices change initial norm budgets; no assertion arbitrary long or infinitely repeated divergence of one fixed datum. Exact actual local dominance countertest only.
 
GLOBAL REGULARITY OPEN. J_E/A,¾D3 protected.
