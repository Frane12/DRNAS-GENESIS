// Exact tensor checks, not PDE evidence.
"use strict";
let seed=20261226n;const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n;};
let cases=0;const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const tr=T=>T[0][0]+T[1][1]+T[2][2];
const norm=T=>T.reduce((s,row)=>s+dot(row,row),0n);
const de=(i,j)=>i===j?1n:0n;
const sym0=()=>{const a=rand(),b=rand(),x=rand(),y=rand(),z=rand();return [[a,x,y],[x,b,z],[y,z,-a-b]];};
const sym=()=>{const T=sym0();T[2][2]+=rand();return T;};
const idx=[0,1,2], tensor=f=>idx.map(i=>idx.map(j=>idx.map(k=>f(i,j,k))));
const inn=(H,K)=>idx.reduce((s,i)=>s+idx.reduce((ss,j)=>ss+dot(H[i][j],K[i][j]),0n),0n);
const D=H=>idx.map(i=>idx.reduce((s,j)=>s+H[i][j][j],0n));
const L=H=>idx.map(k=>idx.reduce((s,i)=>s+H[i][i][k],0n)); // "B" constraint, not palinstrophy B 
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const mul=(a,n)=>a.map(x=>n*x);
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
const assert=x=>{if(!x)throw Error("identity mismatch");};
const checks={angular:0,traceless:0,gram:0,minimum:0,projection:0,slack:0};
for(let n=0;n<4096;n++){
  const S=sym0(), d=[rand(),rand(),rand()], T=sym(), f=[rand(),rand(),rand()];
  // Spherical unnormalized degree-two and -four contractions, multiplied by 15/(4π).
  let tn2=0n, nTn2=0n;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
    tn2+=5n*S[i][j]*S[i][k]*de(j,k);
    for(let l=0;l<3;l++)nTn2+=S[i][j]*S[k][l]*(de(i,j)*de(k,l)+de(i,k)*de(j,l)+de(i,l)*de(j,k));
  }
  assert(tn2===5n*norm(S));assert(nTn2===2n*norm(S));assert(tn2-nTn2===3n*norm(S));checks.angular+=3;
  const Q=T.map((row,i)=>row.map((x,j)=>3n*x-tr(T)*de(i,j)));
  assert(tr(Q)===0n);assert(norm(Q)===9n*norm(T)-3n*tr(T)**2n);
  assert(S.reduce((s,row,i)=>s+dot(row,Q[i]),0n)===3n*S.reduce((s,row,i)=>s+dot(row,T[i]),0n));
  const O=d.map((x,i)=>d.map((y,j)=>3n*x*y-dot(d,d)*de(i,j)));
  assert(tr(O)===0n);assert(norm(O)===6n*dot(d,d)**2n);checks.traceless+=5;
  // adjoint B* times 2, D* exact.
  const Da=tensor((i,j,k)=>d[i]*de(j,k)), Ba2=tensor((i,j,k)=>de(i,j)*f[k]+de(i,k)*f[j]);
  assert(eq(D(Da),mul(d,3n)));assert(eq(L(Da),d));assert(eq(D(Ba2),mul(f,2n)));assert(eq(L(Ba2),mul(f,4n)));checks.gram+=4;
  // Hmin times 10, exact.
  const H10=tensor((i,j,k)=>4n*d[i]*de(j,k)-de(i,j)*d[k]-de(i,k)*d[j]);
  assert(eq(D(H10),mul(d,10n)));assert(eq(L(H10),[0n,0n,0n]));
  assert(inn(H10,H10)===40n*dot(d,d));
  const Sdd=dot(d,S.map(row=>dot(row,d)));
  const Td=tensor((i,j,k)=>d[i]*S[j][k]);
  assert(inn(H10,Td)===-2n*Sdd);checks.minimum+=4;
  // Projection correction for Td times 10: -2D*(Sd)+6B*(Sd).
  const Sd=S.map(row=>dot(row,d));
  const C10=tensor((i,j,k)=>-2n*Sd[i]*de(j,k)+3n*(de(i,j)*Sd[k]+de(i,k)*Sd[j]));
  const P10=tensor((i,j,k)=>10n*Td[i][j][k]-C10[i][j][k]);
  assert(eq(D(Td),[0n,0n,0n]));assert(eq(L(Td),Sd));assert(eq(D(P10),[0n,0n,0n]));assert(eq(L(P10),[0n,0n,0n]));
  assert(inn(C10,C10)===60n*dot(Sd,Sd));assert(inn(C10,P10)===0n);
  assert(inn(P10,P10)===100n*dot(d,d)*norm(S)-60n*dot(Sd,Sd));checks.projection+=7;
  const m=1n+(rand()+15n), c=m*2n/3n, v=rand()+15n;
  assert(v*m+(m-c)**2n+c*(3n*m-c)===m*(v+m+c));checks.slack++;cases++;
}
console.log(JSON.stringify({cases,checks,assertions:Object.values(checks).reduce((a,b)=>a+b,0),passed:true,scope:"Exact finite tensor contractions and ledger algebra, not PDE/continuum proof"}));
