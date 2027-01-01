// Algebraic control only: positive kernels and real scale multipliers, NOT DNS.
// Run: node renewal_control.js
const Q=(2/17)**1.5, rho=8*Q;
if(!(rho<1 && 2n**33n<17n**9n)) throw Error("wrong constants");
let seed=20270101;
function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32;}
const n=6,d=4,zero=()=>Array.from({length:n},()=>Array(d).fill(0));
const norm=v=>Math.hypot(...v), dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const add=(a,b)=>a.map((v,i)=>v.map((x,j)=>x+b[i][j]));
const mul=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,x,i)=>s+x*B[i][j],0)));
const diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:0));
const eye=()=>diag(Array(n).fill(1)), maxNorm=A=>Math.max(...A.map(norm));
let chainError=0, angleError=0, oldExcess=0, massExcess=0, recurrenceExcess=0;
for(let trial=0;trial<128;trial++){
 const N=2+Math.floor(rand()*11), U=[],J=[],F=[],B0=zero().map(v=>v.map(()=>2*rand()-1));
 for(let k=0;k<N;k++){
  U.push(Array.from({length:n},()=>{let a=Array.from({length:n},()=>rand()+.001),s=a.reduce((s,v)=>s+v,0);return a.map(v=>v/s);}));
  J.push(diag(Array.from({length:n},()=>1/64+(Q-1/64)*rand())));
  F.push(zero().map(v=>v.map(()=>2*rand()-1)));
 }
 let direct=B0, old=B0, previous=maxNorm(B0);
 for(let k=0;k<N;k++){
  let finish=add(mul(U[k],direct),F[k]); old=mul(U[k],old);
  recurrenceExcess=Math.max(recurrenceExcess,maxNorm(finish)-previous-maxNorm(F[k]));
  if(k<N-1){direct=mul(J[k],finish);old=mul(J[k],old);previous=maxNorm(direct);}else direct=finish;
 }
 oldExcess=Math.max(oldExcess,maxNorm(old)-Q**(N-1)*maxNorm(B0));
 let reconstructed=old.map(v=>v.slice()), P=eye(),history=Array.from({length:n},()=>[]);
 for(let i=N-1;i>=0;i--){
  // F_i is injected at the end of record i; from there use future jumps and U.
  for(let x=0;x<n;x++){
   massExcess=Math.max(massExcess,P[x].reduce((s,v)=>s+v,0)-Q**(N-1-i));
   for(let y=0;y<n;y++){
    let weight=P[x][y]*norm(F[i][y]);
    if(weight>0)history[x].push([weight,F[i][y].map(c=>c/norm(F[i][y]))]);
   }
  }
  reconstructed=add(reconstructed,mul(P,F[i]));
  if(i)P=mul(mul(P,U[i]),J[i-1]);
 }
 for(let x=0;x<n;x++){
  chainError=Math.max(chainError,norm(direct[x].map((v,a)=>v-reconstructed[x][a])));
  let hist=history[x], W=direct[x].map((v,a)=>v-old[x][a]),M=hist.reduce((s,z)=>s+z[0],0),D=0;
  for(let [m,e] of hist)for(let [mm,ee] of hist)D+=m*mm*e.reduce((s,v,a)=>s+(v-ee[a])**2,0)/2;
  angleError=Math.max(angleError,Math.abs(norm(W)**2-(M*M-D)));
 }
}
let j=4096,delta=0;
for(let J of [8,16,32,64,128,256,512,1024,2048,4096]){
 // Positive, irregular energy series: x_j=1/(j+2)^2 times sparse larger spikes.
 let xs=Array.from({length:J},(_,i)=>{let k=J+i;return 1/(k+2)**2+(((k&(k-1))===0)?1/(Math.log2(k)+1)**2:0);});
 let E=xs.reduce((s,x)=>s+x,0), lhs=xs.reduce((s,x)=>s+x**(-3),0);
 if(lhs+1e-10*lhs<J**4/E**3)throw Error("Jensen");
 delta=Math.max(delta,(J**4/E**3)/lhs);
}
let result={trials:128,Q,rho,oldFactor:8*Q**.75,chainError,angleError,oldExcess,massExcess,recurrenceExcess,maxJensenLowerRatio:delta};
if(Math.max(chainError,angleError,oldExcess,massExcess,recurrenceExcess)>1e-11)throw Error(JSON.stringify(result));
console.log(JSON.stringify(result,null,2));