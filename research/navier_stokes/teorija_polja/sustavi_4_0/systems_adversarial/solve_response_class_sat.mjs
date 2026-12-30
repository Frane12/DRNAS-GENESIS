// SAT/UNSAT of exact necessary signs, not a discretization of NS.
// Seven one-hot ternary variables: P,Y,Qdot,alpha,g,PD,SD; bit 22 = inside safe basin.
const S=[-1,0,1],names=["P","Y","Qdot","alpha","g","PD","SD"],N=22;
const v=(i,s)=>3*i+s+2, safe=22, C=[];
for(let i=0;i<7;i++){C.push(S.map(s=>v(i,s)));for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)C.push([-v(i,S[a]),-v(i,S[b])]);}
const order=(high,low,strict)=>{for(const a of S)for(const b of S)if(a<b||(strict&&a===0&&b===0))C.push([-v(high,a),-v(low,b)]);};
order(0,1,true);order(1,2,true);order(3,4,false);order(5,6,true);
C.push([-safe,v(2,-1)]); // validated basin implies strict negative Q'
function propag(cl, initial){let a=initial.slice(),change=true;while(change){change=false;for(let row of cl){let satisfied=false,open=[];for(let l of row){let k=Math.abs(l),val=a[k];if(val===0)open.push(l);else if(val===Math.sign(l)){satisfied=true;break;}}if(satisfied)continue;if(open.length===0)return null;if(open.length===1){const l=open[0],k=Math.abs(l);a[k]=Math.sign(l);change=true;}}}return a;}
function solve(cl,assum=[]){let a=Array(N+1).fill(0);for(let l of assum){let k=Math.abs(l);if(a[k]&&a[k]!==Math.sign(l))return null;a[k]=Math.sign(l);}function dfs(a){a=propag(cl,a);if(!a)return null;const k=a.findIndex((x,i)=>i>0&&x===0);if(k<0)return a;for(let s of [1,-1]){let b=a.slice();b[k]=s;let res=dfs(b);if(res)return res;}return null;}return dfs(a);}
function decode(a){return {safe:a[safe]===1,word:names.map((_,i)=>S.find(s=>a[v(i,s)]===1))};}
function satisfies(a,clauses){return clauses.every(c=>c.some(l=>a[Math.abs(l)]===Math.sign(l)));}
function enumerate(assum=[]){let clauses=C.slice(),out=[];while(true){let a=solve(clauses,assum);if(!a)break;if(!satisfies(a,clauses))throw Error("bad SAT model");out.push(decode(a));clauses.push(a.slice(1).map((s,i)=>-s*(i+1)));}return out;}
const all=enumerate(),growing=enumerate([-safe,v(4,1)]);
// Independent audit over all 4374 complete candidate signatures; unit propagation certifies every UNSAT.
let pass=0,fail=0,verifiedUnsat=0;
for(const b of [false,true])for(let n=0;n<3**7;n++){let q=n,w=[];for(let i=0;i<7;i++){w.push(S[q%3]);q=Math.floor(q/3);}const assumption=[b?safe:-safe,...w.map((s,i)=>v(i,s))];const sol=solve(C,assumption);
const expected=w[0]>=w[1]&&w[1]>=w[2]&&[w[0],w[1],w[2]].filter(s=>s===0).length<=1&&w[3]>=w[4]&&w[5]>=w[6]&&!(w[5]===0&&w[6]===0)&&(!b||w[2]===-1);
if(Boolean(sol)!==expected)throw Error("independent gate mismatch");
if(sol){if(!satisfies(sol,C))throw Error("SAT model check");pass++;}
else{let a=Array(N+1).fill(0);for(let l of assumption)a[Math.abs(l)]=Math.sign(l);if(propag(C,a)!==null)throw Error("no unit contradiction");fail++;verifiedUnsat++;}}
if(pass!==360||fail!==4014||all.length!==360||growing.length!==35)throw Error("count");
const result={variables:N,clauses:C.length,nonzeroWords:3**7*2,SAT:pass,UNSAT:fail,unitContradictionsVerified:verifiedUnsat,zeroSeparate:1,maxLabels:pass+1,outsideGrowing:growing.length,models:all,growingModels:growing};
console.log(JSON.stringify(result,null,2));
