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
function moments(a){
const v=[pol([1,0,0,1],[1,2,0,-1]),add(pol([2,1,0,1],[0,1,0,-1]),scale(pol([2,0,1,1]),a)),scale(pol([2,1,0,-1]),a)];
const div=v.map((b,i)=>d(b,i)).reduce(add,empty());if(div.size)throw Error("div");
const lv=v.map(L),llv=lv.map(L),conv=v.map((b,i)=>v.map((c,j)=>mul(c,d(b,j))).reduce(add,empty()));
const dot=(a,b)=>a.map((v,i)=>mul(v,b[i])).reduce(add,empty());
return [gaussian(dot(v,v),2),gaussian(dot(v,lv),2),gaussian(dot(lv,lv),2),gaussian(dot(lv,llv),2),qn(gaussian(dot(conv,lv),3)),qn(gaussian(dot(conv,llv),3)),qn(gaussian(dot(conv,llv.map(L)),3)),gaussian(dot(llv,llv),2)];}
const m0=moments(Q(0)),m1=moments(Q(1)),m2=moments(Q(2)),mn=moments(Q(-1)),diff=m1.map((v,i)=>qs(v,m0[i]));
if(!m2.every((v,i)=>eq(v,qa(m0[i],qm(Q(4),diff[i]))))||!mn.every((v,i)=>eq(v,m1[i])))throw Error("affine");
console.log(JSON.stringify({names:["U","Z","A","B","P","GA","GB","exactC4"],constant:m0.map(str),slope:diff.map(str)}));
const [U,Z,A,B,P,GA,GB,C4]=m1;
const alpha=Q(694089,2840);const Zp=qm(Q(2),qs(qm(alpha,P),A)),Ap=qm(Q(2),qs(qm(alpha,GA),B)),Bp=qm(Q(2),qs(qm(alpha,GB),C4)),D=qs(qd(Ap,A),qm(Q(3),qd(Zp,Z))),D_B=qs(qd(Bp,B),qm(Q(5),qd(Zp,Z))),FullNet=qs(qd(qm(alpha,GA),A),qa(qd(B,A),qd(Z,U)));
if(!eq(D,Q(0))||!eq(D_B,Q(-3395044,367425))||!eq(FullNet,Q(-703,1065)))throw Error("new alpha verification");
console.log({alpha:str(alpha),Zp:str(Zp),Ap:str(Ap),Bp:str(Bp),D_over_nu:str(D),DB_over_nu:str(D_B),fullNet_over_nu:str(FullNet)})
const c=qd(Z,U),m=qd(A,Z),gamma=qd(c,m),j=qa(qs(qd(B,A),qm(Q(2),c)),qm(c,gamma)),n=qa(FullNet,j);if(!eq(n,Q(708316,769995)))throw Error("actual n");console.log({c:str(c),m:str(m),gamma:str(gamma),JE_A:str(j),n_over_nu:str(n)});
for(let v=1;v<=100;v++){let s=Q(v,10),U=qa(m0[0],qm(diff[0],s)),Z=qa(m0[1],qm(diff[1],s)),A=qa(m0[2],qm(diff[2],s)),B=qa(m0[3],qm(diff[3],s)),P=qm(diff[4],s),GA=qm(diff[5],s),k=qd(qm(Q(2),Z),U),alpha=qd(qa(A,qd(qm(k,Z),Q(2))),P),D=qs(qm(Q(2),qd(qs(qm(alpha,GA),B),A)),qm(Q(3),k));let numerator=qm(Q(-8),qa(qa(qm(Q(367),qm(s,s)),qm(Q(1374),s)),Q(1215)));let denominator=qm(Q(3),qm(qa(s,one),qa(qm(Q(185),s),Q(297))));let expected=qd(numerator,denominator);if(!eq(D,expected))throw Error("family formula");if(qs(Q(-2936,555),D)[0]<=0n)throw Error("strict upper bound");}console.log("100 exact positive s regressions PASS; analytic coefficient identity in note");