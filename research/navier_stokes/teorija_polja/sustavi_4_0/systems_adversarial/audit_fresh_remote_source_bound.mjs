// Exact safe-integer checks for cumulative heat kernels and radial exponents.
import assert from "node:assert/strict";
const cases=[
 ["C same-sign low source",1,2,4,0,2],
 ["C odd low source",2,3,6,0,4],
 ["gW same-sign low source",1,4,4,1,2],
 ["gW odd low source",2,5,5,0,2],
 ["C odd low velocity high source",3,7,7,0,3]
];
for(const [name,n,d,p,extra,denom] of cases)assert(p*n+extra*d===denom*d,name);
let slots=0,oddGeometry=0,kernels=0;
for(let K of [4,8,16,32,64])for(let a=1;a<2*K;a++)for(let b=1;b<2*K;b++)for(let c=1;c<2*K;c++){
 const r=[a,b,c].sort((a,b)=>a-b);
 if(r[2]<K||r[2]>=2*K||r[2]>r[0]+r[1]||4*r[0]>K)continue;
 assert(4*r[1]>=3*K&&r[1]<=2*K);assert(r[2]>=K);
 assert(r[2]-r[1]<=r[0]);slots++;
 // odd smallest: C factor <=2*l^2; S2 factor <= (9K/4)^2*l.
 const l=r[0];assert(16*(r[2]-r[1])*(l+r[1])*(l+r[2])<=81*l*K*K);oddGeometry++;
}
// mu=ln2, integer times, mu*kernel represented using dyadic fixed denominator.
const pow=x=>2**(30-x);
for(let s=-6;s<=24;s++)for(let seed=0;seed<256;seed++){
 let a=0,acc=0;
 for(let j=0;j<6;j++){
  const h=1+((seed>>(j%5))&3),b=a+h,d=1+((seed*7+j*3)%10);
  const lo=Math.max(a,s),hi=Math.min(b,s+d);
  if(lo<hi)acc+=pow(lo-s)-pow(hi-s);
  a=b+((seed+j)%2);
 }
 assert(acc>=0&&acc<=pow(0));kernels++;
}
console.log(JSON.stringify({status:"PASS",exponents:cases.length,slots,oddGeometry,kernels,scope:"algebra and disjoint-reception heat kernels only"}));
