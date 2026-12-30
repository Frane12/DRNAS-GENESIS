// All arithmetic below is exact safe-integer arithmetic; continuous proofs are in the report.
import assert from "node:assert/strict";
let counts={mixed:0,tail:0,pure:0,sigma:0,near:0,fixture:0};
for(let a=1;a<=40;a++)for(let b=a;b<=40;b++)for(let c=1;c<=40;c++){
 if(c<b-a||c>a+b)continue;
 const d=b-a,S=a+b;
 assert((a+c)*(b+c)>=2*c*Math.max(b,c));counts.sigma++;
 // theta<=1/5 => c*delta <= (4 epsilon/(1-epsilon^2))*a*b = (5/6)*a*b.
 if(5*d<=S){assert(6*c*d<=5*a*b);counts.near++}
 for(const s of [-1,1])for(const xi of [-1,0,1]){
  const x=[s*a,s*b,-s*c],r=[a,b,c],T=[(x[2]-x[1])*xi,(x[0]-x[2])*xi,(x[1]-x[0])*xi];
  const sum=f=>T.reduce((n,t,i)=>n+t*f(i),0);
  assert(sum(()=>1)===0);assert(sum(i=>x[i])===0);
  const C=sum(i=>r[i]),P2=sum(i=>r[i]**2);
  assert(C===2*c*T[2]);assert(2*c*P2===(a+c)*(b+c)*C);
  assert(P2===xi*(x[1]-x[0])*(x[2]-x[0])*(x[2]-x[1]));counts.mixed++;
  const cuts=[0,2*a-1,2*a,2*b-1,2*b,2*c-1,2*c];
  for(const R2 of cuts){
   const H0=(2*a>R2?a*T[0]:0)+(2*b>R2?b*T[1]:0),H1=2*c>R2?c*T[2]:0;
   assert(H0===0||Math.sign(H0)===Math.sign(C));
   assert(H1===0||Math.sign(H1)===Math.sign(C));
   assert((H0>0&&H1>0)===(C>0&&2*b>R2&&2*c>R2));counts.tail++;
  }
  const xp=[s*a,s*b,s*c],Tp=[(xp[2]-xp[1])*xi,(xp[0]-xp[2])*xi,(xp[1]-xp[0])*xi];
  assert(Tp.reduce((n,t,i)=>n+t*r[i],0)===0);
  assert(Tp.reduce((n,t,i)=>n+t*r[i]**2,0)===-(b-a)*(c-b)*Tp[1]);counts.pure++;
 }
}
// Explicit resonance vertices for the two separated pure-sign packet fixture.
const v=[[1,0],[0,2],[-1,-2],[-1,0],[0,-2],[1,2]];
let zeroSums=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++){
 counts.fixture++;
 if(v[i][0]+v[j][0]+v[k][0]===0&&v[i][1]+v[j][1]+v[k][1]===0)zeroSums.push([i,j,k].sort((a,b)=>a-b).join(","));
}
assert(zeroSums.length===12&&zeroSums.every(s=>s==="0,1,2"||s==="3,4,5"));
console.log(JSON.stringify({status:"PASS",counts,scope:"algebra and center resonance only; no DNS"}));
