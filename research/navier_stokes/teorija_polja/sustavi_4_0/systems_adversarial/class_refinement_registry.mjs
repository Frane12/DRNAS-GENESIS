// Canonical exact label-scope registry. Not a PDE-realizability oracle.
const G=[[-1,-1,-1],[0,-1,-1],[1,-1,-1],[1,0,-1],[1,1,-1],[1,1,0],[1,1,1]];
const F=[[-1,-1],[0,-1],[1,-1],[1,0],[1,1]],L=[[-1,-1],[0,-1],[0,0],[1,-1],[1,0],[1,1]],S=[-1,0,1];
const labels=[];for(let b=0;b<=1;b++)for(let g=0;g<7;g++)for(let l=0;l<6;l++)for(let f=0;f<5;f++){
 if(b&&G[g][2]!==-1)continue;
 const mask=(g===6?4:0)|(f===4?2:0)|(l===5?1:0);
 labels.push({id:`${b?"SAFE":"OUT"}/G${g}/L${l}/F${f}`,b,g,l,f,mask});}
const outside=labels.filter(x=>!x.b),counts=Array(8).fill(0);for(const x of outside)counts[x.mask]++;
const present=[];for(let s=0;s<256;s++){let words=Array.from({length:8},(_,m)=>m).filter(m=>s&(1<<m)),or=words.reduce((a,b)=>a|b,0);present.push({word:s,masks:words,gate:or===7?"SAT_NECESSARY":"UNSAT_TAIL"});}
const min=[];for(const z of present.filter(z=>z.gate==="SAT_NECESSARY"))if(z.masks.every(m=>z.masks.filter(x=>x!==m).reduce((a,b)=>a|b,0)!==7))min.push(z);
const concrete={};for(const z of min){const n=z.masks.reduce((p,k)=>p*counts[k],1);concrete[z.masks.length]=(concrete[z.masks.length]??0)+n;}
// Refinement K=sgn (log kappa)' from exact 2 S_D-2 Y/Z-2 nu Z/U.
const refined=[],rejected=[];
for(const x of labels)for(const k of S){let forced=G[x.g][1]>=0&&F[x.f][1]<=0;let row={...x,id:x.id+"/K"+(k===-1?"-":k===0?"0":"+"),k};(forced&&k!==-1?rejected:refined).push(row);}
// canonical equality only within the listed finite scope, not full NS histories.
const canon=(scope,ids)=>scope+"|"+[...new Set(ids)].sort().join(",");
const q1=outside.filter(x=>x.mask&4).map(x=>x.id),q2=outside.filter(x=>x.g===6).map(x=>x.id);
if(canon("INITIAL_LABEL_ABSTRACTION",q1)!==canon("INITIAL_LABEL_ABSTRACTION",q2))throw Error("dedup");
if(canon("INITIAL_LABEL_ABSTRACTION",q1)===canon("TERMINAL_HISTORY",q2))throw Error("scope");
const output={labels:labels.length,zeroSeparate:1,maskCounts:counts,macrosets:present.length,macroSAT:present.filter(x=>x.gate==="SAT_NECESSARY").length,macroUNSAT:present.filter(x=>x.gate==="UNSAT_TAIL").length,minimalMaskPatterns:min.map(x=>x.masks),minimalConcreteByCardinality:concrete,kappaRefined:refined.length,kappaRejected:rejected.length,kappaOutsideRefined:refined.filter(x=>!x.b).length,kappaGrowingOutsideRefined:refined.filter(x=>!x.b&&x.l===5).length,labelsAndMasks:labels,macrosetRegistry:present,refinedRegistry:refined,rejectedRegistry:rejected};
if(labels.length!==360||output.macroSAT!==218||min.length!==8||refined.length!==792||rejected.length!==288||concrete[1]!==1||concrete[2]!==434||concrete[3]!==14400)throw Error("count");
console.log(JSON.stringify(output,null,2));
