// Exact integer identities for complex determinant, sweeping and signed source.
// Exponential kernel check uses mu=log(2) and integer time endpoints, with
// mu*K represented as a dyadic rational. No DNS or numerical convergence claim.
import assert from "node:assert/strict";
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[0],-x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]],scale=(x,s)=>[x[0]*s,x[1]*s],eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vscale=(a,s)=>a.map(x=>scale(x,s)),vcomplex=(a,s)=>a.map(x=>mul(x,s));
const dot=(a,b)=>a.reduce((x,v,i)=>add(x,mul(v,b[i])),[0,0]);
const cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const det=(a,b,c)=>dot(a,cross(b,c));
const replace=(a,n,i)=>a.map((v,j)=>i===j?n[j]:v);
const derivative=(a,n)=>[0,1,2].reduce((x,i)=>add(x,det(...replace(a,n,i))),[0,0]);
let counts={complex:0,sweeping:0,positive:0,kernel:0};
for(let t=1;t<=512;t++){
 const v=(i,j)=>Array.from({length:3},(_,k)=>[((t*17+i*7+j*3+k*5)%11)-5,((t*13+i*11+j*5+k*3)%13)-6]);
 const a=[0,1,2].map(j=>v(1,j)),n=[0,1,2].map(j=>v(2,j)),d=det(...a),f=derivative(a,n);
 const r2=[1+t%7,2+t%11,3+t%13],mu=r2.reduce((x,y)=>x+y,0); // viscosity 1
 const drift=n.map((x,i)=>vadd(x,vscale(a[i],-r2[i])));
 assert(eq(derivative(a,drift),sub(f,scale(d,mu))));
 const second=add(add(det(n[0],n[1],a[2]),det(n[0],a[1],n[2])),det(a[0],n[1],n[2]));
 for(const h of [-2,-1,1,2]){
  const lhs=det(...a.map((v,i)=>vadd(v,vscale(n[i],h))));
  const rhs=add(add(d,scale(f,h)),add(scale(second,h*h),scale(det(...n),h*h*h)));
  assert(eq(lhs,rhs));counts.complex++;
 }
 const c=[t%13-6,t%11-5,0];c[2]=-c[0]-c[1];
 assert(eq(derivative(a,a.map((x,i)=>vcomplex(x,[0,c[i]]))),[0,0]));counts.sweeping++;
}
for(let z=-20;z<=20;z++)for(let f=-20;f<=20;f++)for(let mu=1;mu<=10;mu++){
 // Multiply the chi=1/2 inequality by 2. At z=0 use the a.e. derivative zero.
 const zp=Math.max(z,0),dp=z>0?f-mu*z:0,B2=z>0?Math.max(2*f-mu*z,0):0;
 assert(2*dp+mu*zp<=B2);counts.positive++;
}
const pow=x=>2**(20-x);
for(let a=0;a<8;a++)for(let b=a+1;b<=10;b++)for(let d=1;d<=8;d++)for(let s=a-8;s<=b;s++){
 const l=Math.max(a,s),u=Math.min(b,s+d),closed=l<u?pow(l-s)-pow(u-s):0;
 let parts=0;for(let t=l;t<u;t++)parts+=pow(t-s)-pow(t+1-s);
 assert(closed===parts&&closed>=0&&closed<=pow(Math.max(a-s,0)));counts.kernel++;
}
console.log(JSON.stringify({status:"PASS",counts,scope:"algebra and exact dyadic kernel only"}));
