// Exact finite-state liveness projection. This is not a full NS existence solver.
import {execFileSync} from "node:child_process";
import {fileURLToPath} from "node:url";
import assert from "node:assert/strict";
const {rows}=JSON.parse(execFileSync(process.execPath,[fileURLToPath(new URL("./audit_kappa_W_class_refinement.mjs",import.meta.url))],{encoding:"utf8",maxBuffer:16*1024*1024}));
const cnt=Array(32).fill(0);
for(const [safe,g,l,f,,,,c,,w] of rows){
 if(safe)continue;
 cnt[(g===6?4:0)|(f===4?2:0)|(l===5?1:0)|(c===1?8:0)|(w===1?16:0)]++;
}
assert.equal(cnt.reduce((a,b)=>a+b),11466);
const avail=cnt.flatMap((n,i)=>n?[i]:[]);
const or=a=>a.reduce((x,y)=>x|y,0);
let sat=0n;
for(let s=0;s<32;s++){
 const n=avail.filter(m=>!(m&s)).length;
 const parity=s.toString(2).replaceAll("0","").length%2;
 sat+=(parity?-1n:1n)*(1n<<BigInt(n));
}
let minimal=[];
function dfs(chosen,start,mask){
 if(mask===31){
  if(chosen.every((m,i)=>or(chosen.filter((_,k)=>k!==i))!==31))minimal.push(chosen);
  return;
 }
 for(let i=start;i<avail.length;i++){
  const m=avail[i];
  if((mask|m)===mask)continue;
  dfs([...chosen,m],i+1,mask|m);
 }
}
dfs([],0,0);
// Independent characterization: every member of a minimal cover has a private bit.
// Thus enumerate only subsets with cardinality <=5, retaining exactly private-bit covers.
let independent=[];
function check(chosen,start){
 if(or(chosen)===31&&chosen.every((m,i)=>(m&~or(chosen.filter((_,j)=>i!==j)))!==0))independent.push(chosen);
 if(chosen.length===5)return;
 for(let i=start;i<avail.length;i++)check([...chosen,avail[i]],i+1);
}
check([],0);
assert.deepEqual(minimal.map(x=>x.join(",")).sort(),independent.map(x=>x.join(",")).sort());
const formal=1n<<BigInt(avail.length);
assert.equal(formal-sat,325262n);
assert.equal(minimal.length,462);
console.log(JSON.stringify({counts:cnt,available:avail,formal:String(formal),sat:String(sat),unsat:String(formal-sat),minimalCount:minimal.length,minimalLengths:Object.fromEntries([1,2,3,4,5].map(k=>[k,minimal.filter(x=>x.length===k).length])),minimal},null,2));
