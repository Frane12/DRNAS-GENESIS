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
const v=[pol([1,0,0,1],[1,2,0,-1]),pol([2,1,0,1],[0,1,0,-1],[2,0,1,1]),pol([2,1,0,-1])];
const div=v.map((a,i)=>d(a,i)).reduce(add,empty());if(div.size)throw Error("not divergence free");
const lv=v.map(L),llv=lv.map(L);
const conv=v.map((a,i)=>v.map((b,j)=>mul(b,d(a,j))).reduce(add,empty()));
const dot=(a,b)=>a.map((v,i)=>mul(v,b[i])).reduce(add,empty());
const U=gaussian(dot(v,v),2),Z=gaussian(dot(v,lv),2),A=gaussian(dot(lv,lv),2),B=gaussian(dot(lv,llv),2);
const P=qn(gaussian(dot(conv,lv),3)),GA=qn(gaussian(dot(conv,llv),3)),GB=qn(gaussian(dot(conv,llv.map(L)),3)),exactC4=gaussian(dot(llv,llv),2);const expected=[Q(3,2),Q(23,4),Q(241,8),Q(3105,16),Q(4,27),Q(32,27)];const vals=[U,Z,A,B,P,GA];vals.forEach((v,i)=>{if(!eq(v,expected[i]))throw Error("bad Gaussian moment "+i+" got "+str(v))});
// α=β(2/3)^(3/2)/ν = (313/6)*(27/4)
const k_over_nu=qd(qm(Q(2),Z),U),alpha=qm(Q(313,6),Q(27,4));
const target_Z=qm(k_over_nu,Z),actual_Z=qm(Q(2),qs(qm(alpha,P),A));
const target_A=qm(Q(3),qm(k_over_nu,A)),actual_A=qm(Q(2),qs(qm(alpha,GA),B));
const delta=qs(actual_A,target_A),D_over_nu=qd(delta,A);const B_NS=qm(Q(2),qs(qm(alpha,GB),exactC4)),B_req=qm(Q(5),qm(k_over_nu,B));
if(!eq(k_over_nu,Q(23,3))||!eq(target_Z,actual_Z)||!eq(delta,Q(-739,3)))throw Error("scaling mismatch "+str(delta));
console.log(JSON.stringify({divergence:"0",U:str(U),Z:str(Z),A:str(A),B:str(B),P:str(P),GA:str(GA),ratio_GA_P:str(qd(GA,P)),GB:str(GB),exact_Gaussian_C4:str(exactC4),B_NS:str(B_NS),B_required:str(B_req),k_over_nu:str(k_over_nu),alpha:str(alpha),Z_required:str(target_Z),Z_NS:str(actual_Z),A_required:str(target_A),A_NS:str(actual_A),A_difference:str(delta),D_over_nu:str(D_over_nu)},null,2));
