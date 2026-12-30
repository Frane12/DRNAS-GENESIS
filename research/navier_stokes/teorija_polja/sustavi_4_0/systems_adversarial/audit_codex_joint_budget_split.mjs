// Exact rationally parameterized joint cost split; no DNS.
import assert from "node:assert/strict";
let checks=0;
// x=(p/q)^2, y=b_hi/B<=1-x. 1/2 sqrt(x)+1/4 y <=1/2.
for(let q=1n;q<=256n;q++)for(let p=0n;p<=q;p++){
 const xNum=p*p,xDen=q*q,yNum=xDen-xNum;
 // multiply by 4q²
 assert(2n*p*q+yNum<=2n*q*q);checks++;
}
assert(8-1-1===6); // 1/2 -1/16 -1/16 = 3/8 when denominator 16
console.log(JSON.stringify({status:"PASS",checks,scope:"algebra only"}));
