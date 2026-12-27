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

function moments(a,l){
const v=[pol([1,0,0,1],[1,2,0,-1]),add(pol([2,1,0,1],[0,1,0,-1]),scale(pol([2,0,1,1]),a)),scale(pol([2,1,0,-1]),a)];
function LL(b){let r=empty();for(let i=0;i<3;i++)r=add(r,scale(d(d(b,i),i),qn(qm(l[i],l[i]))));return r}
const lv=v.map(LL),llv=lv.map(LL),lll=llv.map(LL),conv=v.map((b,i)=>v.map((c,j)=>mul(c,d(b,j))).reduce(add,empty()));
const dot=(a,b)=>a.map((v,i)=>scale(mul(v,b[i]),qd(one,qm(l[i],l[i])))).reduce(add,empty());
return [gaussian(dot(v,v),2),gaussian(dot(v,lv),2),gaussian(dot(lv,lv),2),gaussian(dot(lv,llv),2),qn(gaussian(dot(conv,lv),3)),qn(gaussian(dot(conv,llv),3)),qn(gaussian(dot(conv,lll),3)),gaussian(dot(llv,llv),2)];}
const pos=x=>x[0]>0n; const num=x=>Number(x[0])/Number(x[1]);const vals=[Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(1),Q(3,2),Q(2),Q(3),Q(4),Q(8)];
const as=[Q(1,4),Q(1,2),Q(1),Q(2),Q(4),Q(8)];
let out=[],count=0,posD=0,all=0,sopos=0;
function evaluate(a,l){
const [U,Z,A,B,P,GA,GB,C4]=moments(a,l);
let c=qd(Z,U),m=qd(A,Z),g=qd(GA,A),p=qd(P,Z),b=qd(B,A),coeff=qs(g,qm(Q(3),p));
if(eq(coeff,zero))return null;
let alpha=qd(qs(b,qm(Q(3),m)),coeff);if(!pos(alpha))return null;
let Zp=qm(Q(2),qs(qm(alpha,P),A)),Ap=qm(Q(2),qs(qm(alpha,GA),B)),Bp=qm(Q(2),qs(qm(alpha,GB),C4)),Up=qm(Q(-2),Z);
let DB=qs(qd(Bp,B),qm(Q(5),qd(Zp,Z))),full=qs(qm(alpha,g),qa(b,c)),gram=qs(qm(U,A),qm(Z,Z)),ell=qd(qs(qm(U,B),qm(Z,A)),gram),S=qs(GA,qm(ell,P)),delta=qs(m,c),md=qd(qs(Ap,qm(m,Zp)),Z),cd=qd(qs(Zp,qm(c,Up)),U);
let AVp=qa(qs(Bp,qm(Q(2),qm(m,Ap))),qm(qm(m,m),Zp)),ZD2p=qa(qm(Zp,qm(delta,delta)),qm(Q(2),qm(Z,qm(delta,qs(md,cd)))));
return {a,l,U,Z,A,B,P,GA,GB,C4,alpha,Zp,Ap,Bp,DB,full,AVp,ZD2p,S};}
for(const a of as)for(const l2 of vals)for(const l3 of vals){count++;let o=evaluate(a,[Q(1),l2,l3]);if(!o||!pos(o.Zp)||!pos(o.Ap)||!pos(o.GA))continue;posD++;if(!pos(o.full))continue;all++;if(pos(o.S))sopos++;out.push({a:str(a),l:o.l.map(str),alpha:str(o.alpha),Zp:num(o.Zp),Ap:num(o.Ap),DB:num(o.DB),full:num(o.full),AVp:num(o.AVp),ZD2p:num(o.ZD2p),S:num(o.S),DBexact:str(o.DB),fullExact:str(o.full)})}
out.sort((a,b)=>Math.abs(a.DB)-Math.abs(b.DB));console.log(JSON.stringify({count,posD,all,sopos,nearest:out.slice(0,15),positiveDB:out.filter(x=>x.DB>0).slice(0,5),negativeDB:out.filter(x=>x.DB<0).slice(0,5)}));