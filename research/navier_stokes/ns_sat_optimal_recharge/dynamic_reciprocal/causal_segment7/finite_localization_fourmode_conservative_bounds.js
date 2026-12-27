#!/usr/bin/env node
// Exact rational conservative radius estimates for frozen alpha=133/125 mode data.
// No sampled pressure or log-integral claim. Every root rounded upwards as rational.
function gcd(a,b){if(a<0n)a=-a;while(b){let t=a%b;a=b;b=t}return a}
function R(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), neg=a=>[-a[0],a[1]],abs=a=>a[0]<0n?neg(a):a,div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n));
const sum=a=>a.reduce(add,R(0)),plus=(...v)=>v.reduce(add,R(0)),times=(...v)=>v.reduce(mul,R(1)),ceil=a=>(a[0]+a[1]-1n)/a[1],vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vscale=(a,b)=>a.map(x=>mul(x,b)),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),cross=(a,b)=>[add(mul(a[1],b[2]),neg(mul(a[2],b[1]))),add(mul(a[2],b[0]),neg(mul(a[0],b[2]))),add(mul(a[0],b[1]),neg(mul(a[1],b[0])))];
const key=k=>k.join(","),kof=k=>k.split(",").map(Number),rv=k=>k.map(x=>R(x)),zero=n=>Array.from({length:n},()=>R(0));
const a=R(133,125),modes=[[[1,-1,0],vscale(rv([2,2,4]),a)],[[1,-1,1],rv([-1,3,4])],[[1,0,0],rv([0,-1,-2])],[[0,1,0],rv([1,0,2])]];
let u=new Map,b=new Map,pot=new Map,A=new Map;
for(let [k,v] of modes)for(let s of [1,-1]){let kk=k.map(x=>x*s),kr=rv(kk);u.set(key(kk),v);b.set(key(kk),cross(kr,v));pot.set(key(kk),vscale(cross(kr,v),div(R(1),dot(kr,kr))));A.set(key(kk),Array.from({length:9},(_,i)=>mul(v[Math.floor(i/3)],kr[i%3])))}
let q=new Map;
for(let [pk,bp] of b)for(let [qk,uq] of u){let p=kof(pk),qq=kof(qk),k=key(p.map((x,i)=>x+qq[i]));q.set(k,vadd(q.get(k)??zero(3),vscale(uq,neg(dot(bp,rv(qq))))))}
let G=new Map;
for(let [k,v] of q){let kk=kof(k),kr=rv(kk),n=dot(kr,kr);if(n[0]===0n)continue;let V=vscale(cross(kr,v),div(R(1),n));G.set(k,Array.from({length:9},(_,i)=>neg(mul(V[Math.floor(i/3)],kr[i%3]))))}
function trProd(m,n){return sum(Array.from({length:9},(_,i)=>mul(m[i],n[3*(i%3)+Math.floor(i/3)])))}
function qFrom(map,sign){let Q=new Map;for(let [pk,m] of map)for(let [qk,n] of map){let p=kof(pk),q=kof(qk),k=key(p.map((x,i)=>x+q[i]));Q.set(k,add(Q.get(k)??R(0),mul(R(sign),trProd(m,n))))}return Q}
const Q=qFrom(A,-1),Q1=qFrom(G,1);
function HFrom(Q){let h=new Map;for(let [k,v] of Q){let kr=rv(kof(k)),n=dot(kr,kr);if(n[0]===0n)continue;h.set(k,Array.from({length:9},(_,i)=>neg(div(mul(mul(v,kr[Math.floor(i/3)]),kr[i%3]),n))))}return h}
let H=HFrom(Q),H1=HFrom(Q1);
function sumAbs(M,scalar=false){return sum([...M.values()].flatMap(v=>scalar?[abs(v)]:v.map(abs)))}
let sums={};for(let [name,M,s] of [["u",u,false],["omega",b,false],["potential",pot,false],["A",A,false],["q",q,false],["G",G,false],["Q",Q,true],["Q1",Q1,true],["H",H,false],["H1",H1,false]]){let r=sumAbs(M,s);sums[name]={exact:r[0]+"/"+r[1],ceil:String(ceil(r))}}
if(!q.get("0,0,0").every(v=>v[0]===0n)||Q.get("0,0,0")[0]!==0n||Q1.get("0,0,0")[0]!==0n)throw Error("zero mode");
const sqrtUp=(a,p=2)=>{let D=10n**50n,N=ceil(mul(a,R(D**BigInt(p)))),lo=0n,hi=1n;while(hi**BigInt(p)<N)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m**BigInt(p)>=N)hi=m;else lo=m}return R(hi,D)};const C=n=>R(n);
function bounds(d){const inv=div(C(1),d),tau=add(pow(add(C(1),inv),3),C(-1)),supRoot=p=>sqrtUp(add(C(1),tau),p),tRoot=p=>sqrtUp(tau,p),E=plus(times(C(2114),inv),times(C(9135),pow(inv,2))),eAp=p=>mul(E,tRoot(p)),eWp=p=>times(C(2),eAp(p)),eQ=plus(times(C(190),eAp(2)),pow(eAp(4),2)),gradChi=times(C(14),inv,tRoot(2)),eH=plus(eQ,times(C(16*259),gradChi)),eW=plus(times(C(132),eWp(2)),pow(eWp(4),2)),aW=times(C(4356),supRoot(2)),aH=times(C(508),supRoot(2)),ePres=plus(times(eW,add(aH,eH)),times(aW,eH),times(tau,C(4356*508))),eqp=p=>plus(times(C(256),eAp(p)),times(C(2),pow(eAp(2*p),2))),eq2=eqp(2),eq6=eqp(6),aQ=times(C(241),supRoot(2)),eQsq=plus(times(C(2),aQ,eq2),pow(eq2,2),times(tau,C(241*241))),ePp=plus(eQsq,ePres),eG2=plus(eq2,times(C(16*241),gradChi)),aG6=plus(times(C(648),add(times(C(241),supRoot(6)),eq6)),times(C(177),supRoot(6))),eG4sq=times(sqrtUp(eG2,2),aG6,sqrtUp(aG6,2)),eH1=plus(times(C(354),eG2),eG4sq,times(C(32*1631),gradChi)),aH1=times(C(3698),supRoot(2)),eRr=plus(times(eW,add(aH1,eH1)),times(aW,eH1),times(tau,C(4356*3698))),eZ=plus(times(C(132),supRoot(2),eWp(2)),pow(eWp(2),2),times(tau,C(4356)));return {tau,eA2:eAp(2),eH,ePp,eRr,eZ,eG2,aG6,eH1}}
const printable=(o,scale=1n)=>Object.fromEntries(Object.entries(o).map(([k,v])=>[k,String(ceil(mul(v,R(scale))))]));
let rows=[];for(let [m,d] of [[4,3],[8,4],[16,6],[32,9],[64,13]]){if(d*d>3*m)throw Error("d lower");rows.push({m,d,ceil:printable(bounds(R(d)))})}
let wide=[];for(let n of [6,8,10,12,14,16,18,20,22,24]){wide.push({d:"1e"+n,ceil_times_1e12:printable(bounds(R(10n**BigInt(n))),10n**12n)})}
const Pp=add(R(248),neg(mul(R(9856,45),pow(a,2)))),Crr=add(R(-2464,9),mul(R(354304,135),pow(a,2)));
function less(a,b){return a[0]*b[1]<b[0]*a[1]}
const T=bounds(R(10n**16n));if(!less(T.ePp,div(Pp,R(2)))||!less(T.eRr,div(Crr,R(2))))throw Error("threshold failed")
console.log(JSON.stringify({sums,rows,wide,periodic_margins:{Pp:Pp[0]+"/"+Pp[1],Crr:Crr[0]+"/"+Crr[1]},certified_raw_L_ge:"1e32",scope:"Envelope bounds only; separate domain/alias and matched periodic log quadrature required."},null,2));