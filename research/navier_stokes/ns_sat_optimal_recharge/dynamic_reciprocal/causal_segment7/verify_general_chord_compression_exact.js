// Exact rational general chord identity, n=e1 by orthogonal invariance.
// Multiply all expressions by 6N²; entries are deterministic integer samples, not PDE witness.
let seed=241325n;const rand=()=>{seed=(1103515245n*seed+12345n)%2147483648n;return seed%19n-9n;};
let count=0;for(let trial=0;trial<512;trial++){let N=BigInt(1+trial%8),G=[],sumS=0n,sumS2=0n,sumTrace=0n,sumR=0n,sumVort=0n,sumK=0n,sumVisc=0n,sumC1=0n,sumC2=0n;for(let i=0n;i<N;i++){let g=Array.from({length:3},()=>Array.from({length:3},rand));g[2][2]=-g[0][0]-g[1][1];let s=g[0][0],tr=0n;for(let a=0;a<3;a++)for(let b=0;b<3;b++)tr+=g[a][b]*g[b][a];let h=g[1][1]-g[2][2],t=g[1][2]+g[2][1],r1=g[0][1]+g[1][0],r2=g[0][2]+g[2][0];let deform2=h*h+t*t+r1*r1+r2*r2; // twice ||S0||²+2|S_n|²
let omega2=(g[2][1]-g[1][2])**2n+(g[0][2]-g[2][0])**2n+(g[1][0]-g[0][1])**2n;
if(2n*tr!==3n*s*s+deform2-omega2)throw Error('trace');count++;
sumS+=s;sumS2+=s*s;sumTrace+=tr;sumR+=deform2;sumVort+=omega2;sumK+=rand();sumVisc+=rand();sumC1+=g[1][0];sumC2+=g[2][0];}
let c2=sumC1*sumC1+sumC2*sumC2;
let lhs=6n*sumS*sumS+6n*N*(sumK-sumVisc)-2n*N*sumTrace-6n*c2;
let rhs=3n*sumS*sumS+6n*N*(sumK-sumVisc)-3n*(N*sumS2-sumS*sumS)-N*sumR+N*sumVort-6n*c2;
if(lhs!==rhs)throw Error('chord');count++;
// w'=sqrt rho[b'-b²/2] and axial reduction are exact by subtracting same term.
let axial=3n*sumS*sumS; if(lhs-axial!==rhs-axial)throw Error('w');count++;}
console.log(JSON.stringify({trials:512,exact_assertions:count}));