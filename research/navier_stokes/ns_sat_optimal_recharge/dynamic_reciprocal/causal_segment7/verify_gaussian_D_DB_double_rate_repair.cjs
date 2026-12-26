// Exact Gaussian polynomial regression. No quadrature or floating point in identities.
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const zero=Q(0),one=Q(1),qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>Q(-a[0],a[1]),qs=(a,b)=>qa(a,qn(b)),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],str=a=>a[0]+"/"+a[1];
const key=v=>v.join(","),unkey=k=>k.split(",").map(Number),empty=()=>new Map(),mono=(v,n)=>new Map([[key(v),Q(n)]]),pol=(...terms)=>terms.reduce((s,[x,y,z,c])=>add(s,mono([x,y,z],c)),empty());
function add(a,b){let r=new Map(a);for(let[k,v]of b){let t=qa(r.get(k)||zero,v);if(eq(t,zero))r.delete(k);else r.set(k,t)}return r}
function scale(a,c){return new Map([...a].map(([k,v])=>[k,qm(v,c)]).filter(([k,v])=>!eq(v,zero)))}
function mul(a,b){let r=empty();for(let[ka,va]of a)for(let[kb,vb]of b){let x=unkey(ka),y=unkey(kb);let k=key(x.map((v,i)=>v+y[i]));let t=qa(r.get(k)||zero,qm(va,vb));if(eq(t,zero))r.delete(k);else r.set(k,t)}return r}
function deriv(a,i){let r=empty();for(let[k,v]of a){let x=unkey(k);if(x[i]){let c=x[i]--;r=add(r,new Map([[key(x),qm(v,Q(c))]]))}}return r}
function d(a,i){let x=[0,0,0];x[i]=1;return add(deriv(a,i),scale(mul(a,mono(x,1)),Q(-1)))}
function L(a){let r=empty();for(let i=0;i<3;i++)r=add(r,d(d(a,i),i));return scale(r,Q(-1))}
function gaussian(p,den){let s=zero;for(let[k,v]of p){let x=unkey(k);if(x.some(n=>n%2))continue;let w=v;for(let n of x)for(let j=1;j<=n/2;j++)w=qm(w,Q(2*j-1,den));s=qa(s,w)}return s}

function curlPotential(j,monomial){let a=[empty(),empty(),empty()];a[j]=monomial;return [add(d(a[2],1),scale(d(a[1],2),Q(-1))),add(d(a[0],2),scale(d(a[2],0),Q(-1))),add(d(a[1],0),scale(d(a[0],1),Q(-1)))]}
const specs=[[2,[1,1,0],1],[0,[2,0,0],-1],[0,[0,1,1],1],[1,[1,0,1],1],[1,[0,2,0],-1],[2,[0,0,2],-1],[2,[1,0,0],1],[0,[0,0,1],1],[1,[3,0,0],1],[2,[2,2,0],1]];
const b=specs.map(([j,k,a])=>curlPotential(j,mono(k,a))),n=b.length;
const powers=b.map(v=>{let w=[v];for(let j=1;j<=4;j++)w.push(w[j-1].map(L));return w});
const dot=(a,b)=>a.map((v,i)=>mul(v,b[i])).reduce(add,empty());
const quad=Array.from({length:5},()=>[]);
for(let j=0;j<=4;j++)for(let i=0;i<n;i++)for(let k=i;k<n;k++){let q=gaussian(dot(b[i],powers[k][j]),2);if(i!==k)q=qm(Q(2),q);if(!eq(q,zero))quad[j].push({i,k,q});}
const cubic=Array.from({length:3},()=>new Map());
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
let v=b[j].map((p,l)=>b[i].map((c,r)=>mul(c,d(p,r))).reduce(add,empty()));
for(let k=0;k<n;k++)for(let m=1;m<=3;m++){let q=qn(gaussian(dot(v,powers[k][m]),3));if(eq(q,zero))continue;let key=[i,j,k].sort((a,b)=>a-b).join(",");let t=qa(cubic[m-1].get(key)||zero,q);if(eq(t,zero))cubic[m-1].delete(key);else cubic[m-1].set(key,t)}
}
const terms=quad.map(t=>t.map(x=>({idx:[x.i,x.k],q:x.q}))).concat(cubic.map(t=>[...t].map(([key,q])=>({idx:key.split(",").map(Number),q}))));
function lcm(a,b){return a/gcd(a,b)*b}
const forms=terms.map(t=>{let den=t.reduce((a,x)=>lcm(a,x.q[1]),1n);return {den,term:t.map(x=>({idx:x.idx,v:x.q[0]*(den/x.q[1])}))}});
function moment(j,coeff){let f=forms[j],v=0n;for(let t of f.term){let w=t.v;for(let i of t.idx)w*=coeff[i];v+=w}return Q(v,f.den)}
const pos=x=>x[0]>0n;const num=x=>Number(x[0])/Number(x[1]);
function evalC(co){let q=co.map(BigInt);let [U,Z,A,B,C4,P,GA,GB]=forms.map((_,j)=>moment(j,q));if(!pos(U)||!pos(Z)||!pos(A))return null;
let c=qd(Z,U),m=qd(A,Z),g=qd(GA,A),p=qd(P,Z),b=qd(B,A),coeff=qs(g,qm(Q(3),p));if(eq(coeff,zero))return null;let alpha=qd(qs(b,qm(Q(3),m)),coeff);if(!pos(alpha))return null;
let Zp=qm(Q(2),qs(qm(alpha,P),A)),Ap=qm(Q(2),qs(qm(alpha,GA),B)),Bp=qm(Q(2),qs(qm(alpha,GB),C4)),Up=qm(Q(-2),Z);
if(!pos(Zp)||!pos(Ap)||!pos(GA))return null;let DB=qs(qd(Bp,B),qm(Q(5),qd(Zp,Z))),full=qs(qm(alpha,g),qa(b,c)),gram=qs(qm(U,A),qm(Z,Z)),ell=qd(qs(qm(U,B),qm(Z,A)),gram),S=qs(GA,qm(ell,P)),delta=qs(m,c),md=qd(qs(Ap,qm(m,Zp)),Z),cd=qd(qs(Zp,qm(c,Up)),U);
let AVp=qa(qs(Bp,qm(Q(2),qm(m,Ap))),qm(qm(m,m),Zp)),ZD2p=qa(qm(Zp,qm(delta,delta)),qm(Q(2),qm(Z,qm(delta,qs(md,cd)))));
return {co,U,Z,A,B,P,GA,GB,C4,alpha,Zp,Ap,Bp,DB,full,AVp,ZD2p,S};}
function serial(x){let out={};for(const [k,v]of Object.entries(x))out[k]=k==="co"?v:str(v);return out}

const lo=(a,b)=>a[0]*b[1]<b[0]*a[1],mn=xs=>xs.reduce((a,b)=>lo(a,b)?a:b),mx=xs=>xs.reduce((a,b)=>lo(a,b)?b:a),pt=a=>[a,a],I=(n,d=1)=>pt(Q(n,d));
const ia=(a,b)=>[qa(a[0],b[0]),qa(a[1],b[1])],ineg=a=>[qn(a[1]),qn(a[0])],isu=(a,b)=>ia(a,ineg(b)),im=(a,b)=>{let r=[qm(a[0],b[0]),qm(a[0],b[1]),qm(a[1],b[0]),qm(a[1],b[1])];return[mn(r),mx(r)]},id=(a,b)=>{if(!lo(b[1],zero)&&!lo(zero,b[0]))throw Error("zero divisor");return im(a,[qd(one,b[1]),qd(one,b[0])])},ip=a=>pos(a[0]);
const center=[128,0,-64,192,0,64,192,192,0,0];
function imoment(j,coeff){let f=forms[j],v=I(0);for(let t of f.term){let w=pt(Q(t.v));for(let i of t.idx)w=im(w,coeff[i]);v=ia(v,w)}return id(v,pt(Q(f.den)))}
function interval(t0,t1){let coeff=center.map(x=>I(x));coeff[0]=[qa(Q(128),t0),qa(Q(128),t1)];
let [U,Z,A,B,C4,P,GA,GB]=forms.map((_,j)=>imoment(j,coeff));
let c=id(Z,U),m=id(A,Z),g=id(GA,A),p=id(P,Z),b=id(B,A),coeffD=isu(g,im(I(3),p)),alpha=id(isu(b,im(I(3),m)),coeffD);
let Zp=im(I(2),isu(im(alpha,P),A)),Ap=im(I(2),isu(im(alpha,GA),B)),Bp=im(I(2),isu(im(alpha,GB),C4)),Up=im(I(-2),Z);
let DB=isu(id(Bp,B),im(I(5),id(Zp,Z))),full=isu(im(alpha,g),ia(b,c)),gram=isu(im(U,A),im(Z,Z)),ell=id(isu(im(U,B),im(Z,A)),gram),S=isu(GA,im(ell,P)),delta=isu(m,c),md=id(isu(Ap,im(m,Zp)),Z),cd=id(isu(Zp,im(c,Up)),U);
let AVp=ia(isu(Bp,im(I(2),im(m,Ap))),im(im(m,m),Zp)),ZD2p=ia(im(Zp,im(delta,delta)),im(I(2),im(Z,im(delta,isu(md,cd)))));
return {U,Z,A,B,P,GA,GB,C4,alpha,Zp,Ap,Bp,DB,full,AVp,ZD2p,S,gram};
}
let required=["U","Z","A","B","P","GA","alpha","Zp","Ap","full","AVp","ZD2p","S","gram"],minima={};let N=256;for(let i=0;i<N;i++){let r=interval(Q(i,N),Q(i+1,N));for(let k of required){if(!ip(r[k]))throw Error("not positive "+i+" "+k+" "+str(r[k][0]));minima[k]=minima[k]===undefined?r[k][0]:mn([minima[k],r[k][0]])}}
let t0=zero,t1=one;if(interval(t0,t0).DB[1][0]>=0n||!pos(interval(t1,t1).DB[0]))throw Error("endpoint");
for(let j=0;j<30;j++){let mid=qd(qa(t0,t1),Q(2)),r=interval(mid,mid).DB;if(r[0][0]===0n){t0=mid;t1=mid;break}if(pos(r[0]))t1=mid;else t0=mid}
let rr=interval(t0,t1);
function floorScaled(x,scale=1000000n){let n=x[0]*scale,d=x[1];return n>=0n?n/d:-((-n+d-1n)/d)}
function ceilScaled(x,scale=1000000n){return -floorScaled(qn(x),scale)}
const dir=v=>[floorScaled(v[0]).toString(),ceilScaled(v[1]).toString()];
const endpoint=[interval(zero,zero).DB,interval(one,one).DB];
let out={boxes:N,scale:"1000000",minimaDown:Object.fromEntries(Object.entries(minima).map(([k,v])=>[k,floorScaled(v).toString()])),root:[str(t0),str(t1)],DBEndpoints:endpoint.map(v=>v.map(str)),rootBoundsOutward:Object.fromEntries(Object.entries(rr).map(([k,v])=>[k,dir(v)]))};console.log(JSON.stringify(out));