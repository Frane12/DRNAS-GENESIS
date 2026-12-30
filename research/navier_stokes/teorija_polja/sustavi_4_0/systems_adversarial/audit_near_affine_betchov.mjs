// Exact integer polynomial checks for angular fourth moments and Betchov decomposition.
import assert from "node:assert/strict";
const tr=A=>A[0][0]+A[1][1]+A[2][2],T=A=>A[0].map((_,j)=>A.map(r=>r[j])),mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0))),add=(A,B,sign=1)=>A.map((r,i)=>r.map((x,j)=>x+sign*B[i][j]));
const delta=(a,b)=>a===b?1:0;let count=0;
for(let seed=1;seed<=4096;seed++){
 const A=[0,1,2].map(i=>[0,1,2].map(j=>(seed*(i*3+j+3)+i*7+j*11)%23-11));
 A[2][2]=-A[0][0]-A[1][1];
 const S=add(A,T(A)),O=add(A,T(A),-1),B=mul(T(A),A);
 // S and O are twice the symmetric/antisymmetric matrices.
 const s3=tr(mul(mul(S,S),S)),so2=tr(mul(mul(S,O),O));
 assert(8*tr(mul(mul(A,A),A))===s3+3*so2);
 assert(4*tr(mul(B,S))===s3-so2);
 let moment=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)for(let l=0;l<3;l++)
  moment+=B[i][j]*A[k][l]*(delta(i,j)*delta(k,l)+delta(i,k)*delta(j,l)+delta(i,l)*delta(j,k));
 assert(moment===tr(B)*tr(A)+tr(mul(B,S)));count++;
}
const A=[[-2,0,0],[0,1,0],[0,0,1]];
assert(tr(A)===0&&tr(mul(mul(A,A),A))===-6);
console.log(JSON.stringify({status:"PASS",count,scope:"integer matrix and angular polynomial identities only; no DNS"}));
