// Exact independent torus Fourier-jet regression for cyclic parity-broken profile.
// Periodic normalization: normalized Haar L2 inner product; no R3 inference from finite modes.
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n}
function Q(n,d=1){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
let z=Q(0),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,j)=>Q(a[0]**BigInt(j),a[1]**BigInt(j)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],pos=a=>a[0]>0n;
const C=(a=0,b=0)=>[Q(a),Q(b)],cz=C(),ca=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],cn=a=>[neg(a[0]),neg(a[1])],cm=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))],cr=(a,r)=>[mul(a[0],r),mul(a[1],r)],ci=a=>[a[1],neg(a[0])],cj=a=>[a[0],neg(a[1])],is0=a=>eq(a[0],z)&&eq(a[1],z);
const key=k=>k.join(","),kv=k=>k.split(",").map(Number),lam=k=>k.reduce((s,x)=>s+x*x,0),vdot=(a,k)=>a.reduce((s,x,i)=>ca(s,cr(x,Q(k[i]))),cz);
function plus(A,B){let C=new Map(A);for(let [k,v] of B){const w=C.get(k)||[cz,cz,cz];C.set(k,w.map((a,i)=>ca(a,v[i])))}return new Map([...C].filter(([k,v])=>v.some(a=>!is0(a))))}
function bilinear(U,V){let raw=new Map();for(let [pk,u] of U){let p=kv(pk);for(let [qk,v] of V){let q=kv(qk),k=p.map((x,i)=>x+q[i]);let d=vdot(u,q),f=v.map(x=>ci(cm(d,x)));raw=plus(raw,new Map([[key(k),f]]))}}
let res=new Map();for(let [ks,w] of raw){let k=kv(ks),l=lam(k);if(!l)continue;let d=vdot(w,k);let p=w.map((a,i)=>ca(a,cn(cr(d,Q(k[i],l)))));if(p.some(a=>!is0(a)))res.set(ks,p)}return res}
function inner(U,V,j){let sum=z;for(let [ks,a] of U){let b=V.get(ks);if(!b)continue;let r=pow(Q(lam(kv(ks))),j);for(let i=0;i<3;i++)sum=add(sum,mul(r,cm(cj(a[i]),b[i])[0]))}return sum}
function moment(U,j){return inner(U,U,j)}
function runCase(mode){const U=new Map();if(mode==="far"){for(let rr of [1,2])for(let i=0;i<3;i++){let k=[0,0,0];k[i]=rr;let a=[cz,cz,cz];const amp=rr===1?Q(1):Q(1,100);a[(i+1)%3]=i===0?[z,amp]:[amp,z];U.set(key(k),a);U.set(key(k.map(t=>-t)),a.map(cj))}}else{for(let i=0;i<3;i++)for(let d of [0,-1,1]){let k=[0,0,0];k[i]=10;k[(i+1)%3]=d;let a=[cz,cz,cz];const amp=d===0?Q(1):Q(1,100);a[(i+1)%3]=i===0?[z,amp]:[amp,z];let p=vdot(a,k);a=a.map((x,j)=>ca(x,cn(cr(p,Q(k[j],lam(k))))));U.set(key(k),a);U.set(key(k.map(t=>-t)),a.map(cj))}}
let N=bilinear(U,U),F=plus(bilinear(U,N),bilinear(N,U));
let u=moment(U,0),Z=moment(U,1),A=moment(U,2),B=moment(U,3),m=div(A,Z),c=div(Z,u),del=sub(m,c),G=sub(mul(u,A),pow(Z,2)),ell=div(sub(mul(u,B),mul(Z,A)),G);
let jp=[0,1,2,3].map(j=>add(inner(F,U,j),inner(N,N,j)));
const zd=mul(Q(2),jp[1]),ad=mul(Q(2),jp[2]),bd=mul(Q(2),jp[3]),V2=add(sub(bd,mul(Q(2),mul(m,ad))),mul(pow(m,2),zd)),delta2=sub(div(sub(ad,mul(m,zd)),Z),div(zd,u)),W2=add(mul(zd,pow(del,2)),mul(Q(2),mul(Z,mul(del,delta2)))),orth=sub(jp[2],mul(ell,jp[1]));
let tests=[...Array.from({length:4},(_,j)=>eq(inner(N,U,j),z)),eq(jp[0],z),eq(inner(F,U,0),neg(moment(N,0))),pos(G),mode==="near"?pos(orth):pos(neg(orth)),pos(jp[1]),pos(jp[2]),pos(jp[3]),pos(V2),pos(W2),pos(sub(div(jp[2],A),div(mul(Q(2),jp[1]),Z)))];if(!tests.every(Boolean))throw Error("failed check "+tests.map((v,i)=>v?null:i).filter(v=>v!==null));
const T=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[...U.values()].reduce((s,a)=>add(s,cm(cj(a[i]),a[j])[0]),z)));for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(!eq(T[i][j],i===j?div(u,Q(3)):z))throw Error("not isotropic");const str=x=>x[0]+"/"+x[1];
console.log(JSON.stringify({mode,isotropic:true,parent_modes:U.size,generated_modes:N.size,checks:tests.length,energy_transfer_prime:str(jp[0]),Pprime:str(jp[1]),GAprime:str(jp[2]),GBprime:str(jp[3]),orthogonal_prime:str(orth),AV_second:str(V2),ZDelta2_second:str(W2),n_to_record_gap_first:str(sub(div(jp[2],A),div(mul(Q(2),jp[1]),Z)))},null,2));

}
runCase('far');runCase('near');
