// Exact checks of low-frequency anisotropic stress contractions and tensor budget.
// Finite algebra regressions only, not a PDE or continuum proof.
"use strict";
let seed=20261226n;const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n;};
let cases=0,assertions=0;
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const tr=T=>T[0][0]+T[1][1]+T[2][2];
const norm=T=>T.reduce((s,row)=>s+dot(row,row),0n);
const de=(i,j)=>i===j?1n:0n;
const sym0=()=>{const a=rand(),b=rand(),x=rand(),y=rand(),z=rand();return [[a,x,y],[x,b,z],[y,z,-a-b]];};
const idx=[0,1,2], mat=f=>idx.map(i=>idx.map(j=>f(i,j)));
const assert=x=>{if(!x)throw Error("identity mismatch");assertions++;};
for(let n=0;n<4096;n++){
  const S=sym0(), x=[rand(),rand(),rand()], y=[rand(),rand(),rand()];
  const Q=mat((i,j)=>x[i]*x[j]+y[i]*y[j]); // arbitrary rank<=2 PSD example
  const Q3=mat((i,j)=>3n*Q[i][j]-tr(Q)*de(i,j));
  assert(tr(Q3)===0n);
  assert(norm(Q3)===9n*norm(Q)-3n*tr(Q)**2n);
  assert(norm(Q3)<=6n*tr(Q)**2n); // ||Q°||² <= (2/3)tr(Q)²
  let tn2=0n, nTn2=0n;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
    tn2+=5n*S[i][j]*S[i][k]*de(j,k);
    for(let l=0;l<3;l++)nTn2+=S[i][j]*S[k][l]*(de(i,j)*de(k,l)+de(i,k)*de(j,l)+de(i,l)*de(j,k));
  }
  assert(tn2-nTn2===3n*norm(S)); // 15 E|Π_n S n|²=3||S||²
  const k=[rand(),rand(),rand()];
  const A=[[0n,k[0],k[1]],[-k[0],0n,k[2]],[-k[1],-k[2],0n]];
  assert(A.reduce((s,row,i)=>s+dot(row,S[i]),0n)===0n); // skew/sym angular cross
  // (e2-e1)·Q(e1+e2)=Q22−Q11; /2 for normalized directions.
  assert(-Q[0][0]-Q[0][1]+Q[1][0]+Q[1][1]===Q[1][1]-Q[0][0]);
  cases++;
}
// Spherical fourth moments in units 4π/15: ∫n1⁴=3, ∫n1² n2²=1.
const fourth=(i,j,k,l)=>de(i,j)*de(k,l)+de(i,k)*de(j,l)+de(i,l)*de(j,k);
const p1=fourth(0,0,1,1),p2=fourth(0,0,0,0);
assert(p2===3n*p1);assert(2n*(p2-p1)===p1+p2);
assert(fourth(0,0,1,2)===0n); // cross diagonal odd
assert(fourth(0,0,2,2)===fourth(1,1,2,2)); // heat T11=T22
console.log(JSON.stringify({cases,assertions,passed:true,scope:"Exact finite tensor and angular algebra checks, not NS or continuum proof"}));
