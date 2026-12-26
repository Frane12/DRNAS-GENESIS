// Exact integer polynomial/finite algebra regression; proof is in companion note.
"use strict";
let seed=173n; const R=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n;};
let cases=0;
function assert(x){if(!x)throw new Error("identity mismatch")}
for(let t=0;t<4096;t++){
 const n=2+t%11, q=31n;
 // partition weights with common denominator q^n; include fractional ownership
 let p=q**BigInt(n), rest=p; const w=[];
 for(let j=0;j<n;j++){const m=(R()+15n);const a=rest*m/q;w.push(a);rest-=a;}
 w.push(rest); assert(w.reduce((a,b)=>a+b,0n)===p);
 // derivatives of a partition sum to zero (arbitrary integer numerators)
 const v=w.map(()=>R()),l=w.map(()=>R()),g=w.map(()=>R()); 
 for(const a of [v,l,g])a[n]=-a.slice(0,n).reduce((x,y)=>x+y,0n);
 const nu=7n,k=13n,kx=11n;
 const A=v.map((x,i)=>k*(x+nu*l[i])+2n*nu*kx*g[i]);
 const f=w.map(()=>R());
 let direct=0n, jump=0n, common=0n;
 for(let i=0;i<=n;i++){direct+=f[i]*A[i];common+=17n*A[i];for(let j=i+1;j<=n;j++)jump+=(f[i]-f[j])*(w[j]*A[i]-w[i]*A[j]);}
 assert(p*direct===jump);assert(common===0n);
 // Independent source-only account: identical source density, no derivatives.
 const source=R();assert(w.reduce((a,x)=>a+x*source,0n)===p*source);
 cases++;
}
console.log(JSON.stringify({cases,passed:true,scope:"Exact finite algebra regression only; no PDE or uniform closure claimed."},null,2));