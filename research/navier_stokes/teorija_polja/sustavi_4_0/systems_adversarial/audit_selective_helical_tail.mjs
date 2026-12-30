// Exact discrete algebra checks complement, not replace, the continuous inequality.
import assert from "node:assert/strict";
let triangles=0;
for(let k=1n;k<=64n;k++)for(let p=1n;p<=64n;p++)for(let q=1n;q<=64n;q++){
 const d=k>=q?k-q:q-k;
 if(d>p||p>k+q)continue;
 const min=k<q?k:q,m=d*min;
 assert(m<=p*q);assert(m<=p*k);assert(m<=k*q);
 triangles++;
}
const mixed=[];
for(let i=1;i<7;i++){
 const a=[0,1,2].map(j=>(i>>j)&1);
 const selected=a.indexOf(1);
 assert(selected>=0);
 mixed.push(a.filter((_,j)=>j!==selected).reduce((s,x)=>s+x,0));
}
assert.equal(mixed.filter(x=>x===0).length,3);
assert.equal(mixed.filter(x=>x===1).length,3);
// sqrt(2)<283/200 and pi>157/50 imply conservative C_ch>6 nu^2.
// 27(3+2sqrt2) < 16pi^2. First bound: 27*(583/100) < 16*(157/50)^2.
assert(283n**2n>2n*200n**2n);
assert(27n*583n*2500n<16n*157n**2n*100n);
console.log(JSON.stringify({status:"PASS",triangles,mixed:mixed.length,threshold:"C_ch>6 nu^2",scope:"exact algebra only"}));
