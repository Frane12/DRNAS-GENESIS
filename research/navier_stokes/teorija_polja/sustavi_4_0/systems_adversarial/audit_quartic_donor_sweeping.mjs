// Exact quartet cancellation and dyadic far-donor summation checks.
// The continuous Lipschitz symbol bound and thermal integration are proved in the report.
import assert from "node:assert/strict";
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),add=(a,b)=>a.map((x,i)=>x+b[i]);
let quartet=0,dyadic=0,near=0;
for(let seed=1;seed<=4096;seed++){
 const l=[seed%13-6,seed%17-8,seed%11-5],b=[-l[1],l[0],0];
 const p1=[seed%67-33,(seed*3)%71-35,seed%73-36],p2=[(seed*5)%61-30,seed%59-29,(seed*7)%79-39];
 const p3=add(add(p1,p2),l).map(x=>-x),p=[p1,p2,p3];
 const d=p.map(x=>dot(b,x)),T=[seed%17-8,(seed*3)%23-11,(seed*5)%31-15];
 assert(d.reduce((a,b)=>a+b,0)===0);
 assert(d.reduce((acc,x,i)=>acc+x*T[i],0)===d[1]*(T[1]-T[0])+d[2]*(T[2]-T[0]));
 quartet++;
}
for(const d of [4n,5n])for(let r=1n;r<=8192n;r++){
 let sum=0n;
 for(let K=1n;K<2n*r;K*=2n)if(4n*K<2n*r&&K**d<4n*r*r)sum+=K**d;
 const fac=2n**d;
 assert(sum*(fac-1n)<=4n*r*r*fac);dyadic++;
}
for(let a=1;a<=64;a++)for(let b=a;b<=64;b++)for(let c=1;c<=64;c++){
 if(c<b-a||c>a+b||8*(b-a)>a+b)continue;
 const K=Math.max(a,b,c);
 // theta<=1/8 means |B_C| <= 2*c*(a+b)/8; |B2| <= (a+b)*(a+c)*(b+c)/8.
 const BC=2*c*(b-a),B2=(b-a)*(a+c)*(b+c);
 assert(8*BC<=4*K*K);assert(8*B2<=8*K*K*K);near++;
}
console.log(JSON.stringify({status:"PASS",quartet,dyadic,near,scope:"algebra only, no DNS"}));
