// SAT/UNSAT for exact necessary event signatures; not sampled-time edge claims.
// G,F are signs on left/at/right of an event. B is basin status on the same.
// L pair refers to exact one-sided peak slopes AT the event, not distant samples.
const G=[[-1,-1,-1],[0,-1,-1],[1,-1,-1],[1,0,-1],[1,1,-1],[1,1,0],[1,1,1]];
const F=[[-1,-1],[0,-1],[1,-1],[1,0],[1,1]];
const L=[[-1,-1],[0,-1],[0,0],[1,-1],[1,0],[1,1]];
function words(sizes){let a=[[]];for(let n of sizes)a=a.flatMap(w=>Array.from({length:n},(_,i)=>[...w,i]));return a;}
function timeWord(l,c,r,n,persistentZeros){
 if(c%2===0)return l===c&&r===c;
 if(l===c&&r===c)return persistentZeros.includes(c);
 return [c-1,c+1].includes(l)&&[c-1,c+1].includes(r)&&[l,c,r].every(x=>x>=0&&x<n);
}
function gb([l,c,r,bl,bc,br]){
 if(!timeWord(l,c,r,7,[1]))return false; // Y and J cannot vanish identically
 if(![[0,0,0],[0,1,1],[1,1,1]].some(a=>a[0]===bl&&a[1]===bc&&a[2]===br))return false;
 // At basin crossing Qdot is strictly negative in adjacent intervals and at event.
 if(bc&&[l,c,r].some(i=>G[i][2]!==-1))return false;
 return true;
}
const f=w=>timeWord(...w,5,[1,3]);
const lp=([l,r])=>L[l][1]<=L[r][1]&&!(L[l][1]===0&&L[r][1]===0&&L[l][0]!==L[r][0]);
function gate(sizes,valid){
 let offsets=[],N=0;for(let n of sizes){offsets.push(N+1);N+=n;}
 let C=[];const lit=(i,k)=>offsets[i]+k;
 sizes.forEach((n,i)=>{C.push(Array.from({length:n},(_,k)=>lit(i,k)));for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)C.push([-lit(i,a),-lit(i,b)]);});
 const W=words(sizes);for(let w of W)if(!valid(w))C.push(w.map((x,i)=>-lit(i,x)));
 function prop(assum){let A=Array(N+1).fill(0);for(let l of assum)A[l]=1;let change=true;while(change){change=false;for(let row of C){let open=[],yes=false;for(let q of row){let a=A[Math.abs(q)];if(a===Math.sign(q)){yes=true;break;}if(!a)open.push(q);}if(yes)continue;if(!open.length)return null;if(open.length===1){const q=open[0];A[Math.abs(q)]=Math.sign(q);change=true;}}}return A;}
 let sat=[],unsat=0;for(let w of W){const a=prop(w.map((x,i)=>lit(i,x)));if(a){if(!C.every(row=>row.some(q=>a[Math.abs(q)]===Math.sign(q))))throw Error("model");sat.push(w);}else unsat++;if(Boolean(a)!==valid(w))throw Error("gate");}
 return {variables:N,clauses:C.length,candidates:W.length,SAT:sat.length,UNSAT:unsat,models:sat};
}
const globalBasin=gate([7,7,7,2,2,2],gb),spectral=gate([5,5,5],f),peak=gate([6,6],lp);
const total=globalBasin.candidates*spectral.candidates*peak.candidates;
const remaining=globalBasin.SAT*spectral.SAT*peak.SAT;
if(globalBasin.SAT!==41||spectral.SAT!==13||peak.SAT!==23||remaining!==12259)throw Error("count");
console.log(JSON.stringify({globalBasin,spectral,peak,formalEventWords:total,algebraicallyAdmitted:remaining,excluded:total-remaining},null,2));
