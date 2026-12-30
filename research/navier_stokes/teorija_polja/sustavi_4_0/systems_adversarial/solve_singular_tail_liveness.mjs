// Boolean recurrence-liveness gate on the 210 outside-basin labels.
// r_c means "may be visited arbitrarily late". Necessary, not sufficient for NS blowup.
const labels=[];for(let g=0;g<7;g++)for(let l=0;l<6;l++)for(let f=0;f<5;f++)labels.push({g,l,f,id:labels.length+1});
const A=labels.filter(c=>c.g===6).map(c=>c.id),B=labels.filter(c=>c.f===4).map(c=>c.id),C=labels.filter(c=>c.l===5).map(c=>c.id),CNF=[A,B,C];
const set=a=>new Set(a),un=(...s)=>new Set(s.flat());
const groups=[A,B,C],N=labels.length;
const choose=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
function count(k){const F=n=>k===null?2n**BigInt(n):choose(n,k);let excluded=0n;for(let mask=1;mask<8;mask++){const a=groups.filter((_,i)=>mask&(1<<i)),n=N-un(...a).size;excluded+=(a.length%2===1?1n:-1n)*F(n);}return {candidate:F(N),UNSAT:excluded,SAT:F(N)-excluded};}
function gate(allowed){let s=set(allowed),missing=CNF.findIndex(c=>!c.some(x=>s.has(x)));if(missing>=0)return {status:"UNSAT",unitConflict:CNF[missing].map(x=>-x)};const model=new Set(CNF.map(c=>c.find(x=>s.has(x))));if(!CNF.every(c=>c.some(x=>model.has(x))))throw Error("model");return {status:"SAT",model:[...model]};}
let singles=[],pairs=0n,triples=0n;for(let i=1;i<=N;i++){if(gate([i]).status==="SAT")singles.push(labels[i-1]);for(let j=i+1;j<=N;j++){if(gate([i,j]).status==="SAT")pairs++;}}
const fixed=[];for(let k=1;k<=5;k++){const a=count(k);fixed.push({k,...Object.fromEntries(Object.entries(a).map(([k,v])=>[k,String(v)]))});}
if(singles.length!==1||pairs!==count(2).SAT||BigInt(singles.length)!==count(1).SAT)throw Error("count");
const all=count(null);
console.log(JSON.stringify({variables:N,clauses:CNF.length,requiredFamilies:{Qgrowth:A.length,spectralContraction:B.length,peakGrowth:C.length},intersections:{AB:A.filter(x=>B.includes(x)).length,AC:A.filter(x=>C.includes(x)).length,BC:B.filter(x=>C.includes(x)).length,ABC:A.filter(x=>B.includes(x)&&C.includes(x)).length},all:Object.fromEntries(Object.entries(all).map(([k,v])=>[k,String(v)])),bySize:fixed,soleSingleton:singles[0],singletonAndPairQueries:N+N*(N-1)/2},null,2));
