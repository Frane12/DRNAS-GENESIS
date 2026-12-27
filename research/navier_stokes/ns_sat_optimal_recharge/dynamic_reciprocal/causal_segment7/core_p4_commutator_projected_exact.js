#!/usr/bin/env node
"use strict";
// Independent exact rational finite Fourier check. No truncation of generated modes.
const assert=require("node:assert/strict");
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;return b===0n?a:gcd(b,a%b)},lcm=(a,b)=>a/gcd(a,b)*b,key=k=>k.join(","),get=(m,k)=>m.get(k)??[0n,0n],addv=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],sc=(v,s)=>[v[0]*s,v[1]*s];
const field=(d,m)=>{let g=d;for(const v of m.values())for(const x of v)g=gcd(g,x);return {d:d/g,m:new Map([...m].filter(([_,v])=>v[0]||v[1]).map(([k,v])=>[k,v.map(x=>x/g)]))}},z=()=>field(1n,new Map()),add=(a,b)=>{let d=lcm(a.d,b.d);let o=new Map([...a.m].map(([k,v])=>[k,sc(v,d/a.d)]));for(const[k,v]of b.m)o.set(k,addv(get(o,k),sc(v,d/b.d)));return field(d,o)},scale=(a,n,d=1n)=>field(a.d*d,new Map([...a.m].map(([k,v])=>[k,sc(v,n)]))),pr=(a,b)=>{let o=new Map();for(const[ks,v]of a.m)for(const[ls,w]of b.m){let k=ks.split(",").map(Number),l=ls.split(",").map(Number),s=key(k.map((x,i)=>x+l[i]));o.set(s,addv(get(o,s),mul(v,w)))}return field(a.d*b.d,o)},dif=(a,j)=>field(a.d,new Map([...a.m].map(([ks,[r,i]])=>{let k=BigInt(ks.split(",")[j]);return [ks,[-k*i,k*r]]}))),k2=ks=>ks.split(",").map(BigInt).reduce((s,k)=>s+k*k,0n),invL=a=>{let D=[...a.m].reduce((d,[ks])=>lcm(d,k2(ks)||1n),1n);return field(a.d*D,new Map([...a.m].filter(([ks])=>k2(ks)).map(([ks,v])=>[ks,sc(v,D/k2(ks))])))},lap=a=>field(a.d,new Map([...a.m].map(([ks,v])=>[ks,sc(v,-k2(ks))])));
const fadd=(a,b)=>{let d=lcm(a[1],b[1]),n=a[0]*(d/a[1])+b[0]*(d/b[1]),g=gcd(n,d);return[n/g,d/g]},fm=(a,b)=>{let n=a[0]*b[0],d=a[1]*b[1],g=gcd(n,d);if(d<0n)g=-g;return[n/g,d/g]},fn=a=>[-a[0],a[1]],fd=(a,b)=>fm(a,[b[1],b[0]]),ip=(a,b)=>{let s=0n;for(const[k,v]of a.m){let w=get(b.m,k);s+=v[0]*w[0]+v[1]*w[1]}const d=a.d*b.d,g=gcd(s,d);return[s/g,d/g]},vip=(a,b)=>a.reduce((r,x,i)=>fadd(r,ip(x,b[i])),[0n,1n]),fs=a=>a[0]+"/"+a[1];
function modes(factors){let modes=new Map();function insert(k,v){const ks=key(k),x=modes.get(ks)??Array(6).fill(0);modes.set(ks,x.map((a,i)=>a+v[i]))}
for(const ax of [1,2])for(const m of [-1,0,1])for(const s of [-1,1]){let k=[m,0,0];k[ax]=s;let v=m===0?[16,0,0,0,0,0]:[-4,4*m,0,0,0,0];v[2*ax]=-m*s*v[0];v[2*ax+1]=-m*s*v[1];insert(k,v)}
for(const m of [-1,1])for(const i of [-1,1])for(const j of [-1,1])insert([m,i,j],[0,2*m,0,-i,0,-j]);
const pairs=[...modes].filter(([ks])=>ks.split(",").map(Number).find(x=>x!==0)>0);assert.deepEqual(pairs.map(([k])=>k),["0,1,0","1,-1,0","1,1,0","0,0,1","1,0,-1","1,0,1","1,-1,-1","1,-1,1","1,1,-1","1,1,1"]);const out=new Map();for(let i=0;i<pairs.length;i++){let [k,v]=pairs[i];let val=v.map(x=>x*factors[i]);out.set(k,val);out.set(k.split(",").map(x=>-Number(x)).join(","),val.map((x,j)=>j%2?-x:x))}
return out}
function audit(factors){const m=modes(factors);const u=[0,1,2].map(i=>field(16n,new Map([...m].map(([ks,v])=>[ks,v.slice(2*i,2*i+2).map(BigInt)]))));const grad=u=>u.flatMap(a=>[0,1,2].map(j=>dif(a,j))),divT=T=>[0,1,2].map(i=>[0,1,2].map(j=>dif(T[3*i+j],j)).reduce(add,z())),Q=T=>grad(divT(T).map(invL)).map(a=>scale(a,-1n)),prodT=(a,b)=>a.flatMap(x=>b.map(y=>pr(x,y))),vsc=(a,n,d=1n)=>a.map(x=>scale(x,n,d)),vadd=(a,b)=>a.map((x,i)=>add(x,b[i]));
assert.equal([0,1,2].map(j=>dif(u[j],j)).reduce(add,z()).m.size,0);
const Gd=grad(u),w=[add(Gd[7],scale(Gd[5],-1n)),add(Gd[2],scale(Gd[6],-1n)),add(Gd[3],scale(Gd[1],-1n))],q=divT(prodT(u,w)),G=grad(w.map(invL)),W=grad(q.map(invL)),U=vip(u,u),Z=vip(w,w),A=vip(grad(w),grad(w)),P=vip(w,q),p=fd(P,Z),v=vadd(q,vsc(w,-p[0],p[1])),V=vip(v,v),H=vadd(W,vsc(G,...fn(fd(vip(W,G),U))));
assert(prodT(u,w).every(x=>!x.m.has("0,0,0")));assert.equal(fs(vip(G,G)),fs(U));
let tr=z();const S=Gd.map((x,i)=>scale(add(x,Gd[(i%3)*3+Math.floor(i/3)]),1n,2n));for(let i=0;i<3;i++)for(let j=0;j<3;j++)tr=add(tr,pr(Gd[3*i+j],Gd[3*j+i]));
const pg=grad([invL(tr)]),Fp=prodT(pg,w),FJ=Array.from({length:9},z);for(let l=0;l<3;l++){let a=u.map(x=>dif(x,l)),b=w.map(x=>dif(x,l));const bprod=prodT(a,b);for(let i=0;i<9;i++)FJ[i]=add(FJ[i],bprod[i])}
const CP=fn(vip(w,divT(Fp)));const SwDelta=[0,1,2].map(i=>[0,1,2].map(j=>pr(lap(S[3*i+j]),w[j])).reduce(add,z()));const CνOverν=fadd(fm([2n,1n],vip(w.map(lap),q)),vip(w,SwDelta));
const N_raw=vsc(divT(prodT(u,u)),-1n),GA=vip(N_raw,u.map(lap).map(lap)), B3=vip(grad(u.map(lap)),grad(u.map(lap)));
const C=vip(G,W),J1=vip(grad(divT(prodT(w,u)).map(invL)),W),advLinv=w.map((a,i)=>[0,1,2].map(j=>pr(u[j],G[3*i+j])).reduce(add,z())),Jc=fadd(vip(advLinv,q),fn(J1)),Jv=fadd(Jc,fm([2n,1n],fm(p,C))),Vv=vip(vadd(W,vsc(G,-p[0],p[1])),vadd(W,vsc(G,-p[0],p[1])));
const K=fd(fm(U,A),fm(Z,Z)),sq=x=>fm(x,x),sub=(a,b)=>fadd(a,fn(b));
function evaluate(nu){const F=vadd(Fp,vsc(FJ,...fm([2n,1n],nu))),QF=Q(F),Fperp=vadd(QF,vsc(G,...fn(fd(vip(QF,G),U)))),gamma=fd(vip(Fperp,H),vip(H,H)),gamma0=fd(vip(QF,W),vip(W,W)),Y=sub(P,fm(nu,A)),Pp=fadd(vip(q,q),fadd(CP,fm(nu,CνOverν))),Ap=fm([2n,1n],sub(GA,fm(nu,B3))),Yp=sub(Pp,fm(nu,Ap)),Talpha=sub(Yp,fd(fm([4n,1n],sq(Y)),Z)),Vp=sub(fm([2n,1n],vip(grad(v),Fperp)),fadd(fm(fm([2n,1n],p),V),fm(fm([2n,1n],nu),vip(grad(v),grad(v)))));
const FG=vip(QF,G),out={nu,Y,gamma,gamma0,p_minus_gamma:sub(p,gamma),p_minus_gamma0:sub(p,gamma0),Pp,Ap,Yp,Talpha,Vp,Fperp2:vip(Fperp,Fperp),FG,ratioD:fd(fm(Z,FG),fm(U,fadd(vip(q,q),fd(fm([2n,1n],sq(P)),Z))))};
if(nu[0]>0n){const chi=fd(fm(U,Y),fm(nu,sq(Z))),Ctilde=fd(C,fm(nu,Z)),delta=sub(Ctilde,fadd(chi,K)),d0=fd(sq(U),fm([2n,1n],fm(sq(nu),fm(sq(Z),Z)))),c=fd(Z,U),d0c=fm(d0,c),Cp=sub(fadd(fadd(vip(W,W),Jc),FG),fm([2n,1n],fm(nu,P))),Ctilde_s=sub(fm(d0c,Cp),fm(chi,Ctilde)),K_s=sub(fm(fm(nu,d0),Ap),fm(K,fadd([1n,1n],fm([2n,1n],chi)))),chi_s=sub(fm(d0,Talpha),chi),delta_s=sub(sub(Ctilde_s,K_s),chi_s),deltaPart=fadd(delta_s,fm(chi,delta)),DV=fm(d0c,fadd(Vv,Jv)),zeta=fm(d0,V),G1=vadd(grad(w),vsc(G,...fn(c))),cross=fm(d0,vip(G1,vadd(Fperp,vsc(grad(v),...fn(fm([2n,1n],nu))))));assert.equal(fs(deltaPart),fs(sub(sub(DV,zeta),cross)));Object.assign(out,{chi,Ctilde,delta,Cprime:Cp,Ctilde_s,K_s,chi_s,delta_s,deltaPart,DV,zeta,cross})}
return out}
const constants={U,Z,A,P,p,Q:vip(q,q),V,C,Jc,Jv,Vv,VvJv:fadd(Vv,Jv),negativeRatio:fd(fn(Jv),Vv),CP,CνOverν,GA,B3};
return {constants,res:[evaluate([0n,1n]),evaluate([1n,1000n]),evaluate(fd(P,A))]}}
const base=audit(Array(10).fill(1)),adverse=audit([1,3,3,-2,-3,-4,-2,-2,-1,-1]);
assert.equal(fs(base.res[1].gamma),"75345851/215933500");
assert.equal(fs(base.res[1].delta_s),"-156459342461125/1409101444");
assert.equal(fs(adverse.constants.VvJv),"-1690898265647/223475539968");
assert.equal(fs(adverse.constants.negativeRatio),"22946531294641/19564734763347");
assert.equal(fs(adverse.res[0].ratioD),"709003187791/602481270204");
assert.equal(fs(adverse.res[1].gamma),"228397980849/366816894500");
for(const r of adverse.res){assert(r.p_minus_gamma[0]<0n&&r.Vp[0]>0n&&r.Talpha[0]>0n)}
const pack=x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,fs(v)]));console.log(JSON.stringify({base:{constants:pack(base.constants),res:base.res.map(pack)},adverse:{constants:pack(adverse.constants),res:adverse.res.map(pack)}},null,2));
