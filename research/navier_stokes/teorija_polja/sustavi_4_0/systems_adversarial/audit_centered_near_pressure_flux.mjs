// Exact coordinate/gradient algebra and scale exponent checks (not DNS).
import assert from "node:assert/strict";
const norm2=a=>a.reduce((s,x)=>s+x*x,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]);
let viscous=0,transport=0;
for(let t=1;t<=4096;t++){
 const A=Array.from({length:9},(_,i)=>(t*(i+3)+i*7)%29-14),B=Array.from({length:9},(_,i)=>(t*(i+5)+i*11)%31-15);
 A[8]=-A[0]-A[4];B[8]=-B[0]-B[4];
 const minus=norm2(sub(A,B)),plus=norm2(add(A,B)),G=norm2(A)+norm2(B),raw=t%31-15;
 assert(minus+plus===2*G);
 // Multiply by 2: old diffusion e formulation minus G equals new Δ_z e minus difference gradient.
 const old2=2*raw+minus+plus-2*G,new2=2*(raw+minus)-2*minus;
 assert(old2===new2);viscous++;
 const u=[t%11-5,t%13-6,t%17-8],v=[t%19-9,t%23-11,t%29-14],a=[t%7-3,t%31-15,t%37-18],g=[t%41-20,t%43-21,t%47-23];
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 assert(dot(add(u,v),g)-2*dot(a,g)===dot(sub(add(u,v),a.map(x=>2*x)),g));transport++;
}
// L ≥ rho^(1/7) -> rho L^-7/2 ≤ rho^1/2, rho L^-2 ≤ rho^5/7.
assert(2*7-7===7);assert(7-2===5);
// L ≥ (rho*m/nu^2)^(1/2) -> ratio ≤ root.
assert(2-1===1);
console.log(JSON.stringify({status:"PASS",viscous,transport,scope:"algebra only, no DNS"}));
