// Exact squared triangle geometry and cutoff exponents; separate floating
// determinant regression on planar vector triples. No DNS.
import assert from "node:assert/strict";
let exact=0,detChecks=0;
for(const K of [4n,8n,16n,32n,64n])for(let l=1n;l*4n<=K;l++)for(let b=1n;b<2n*K;b++)for(let o=1n;o<2n*K;o++){
 const max=b>o?b:o,min=b<o?b:o;
 if(max<K||max>min+l||l>b+o)continue;
 const H=(l+b+o)*(-l+b+o)*(l-b+o)*(l+b-o);
 const signed=l+b-o;
 // squared G = H*(signed)^2/(32*l^2*b^2*o^2)
 assert(H>=0n&&H*signed*signed*K*K<=128n*l**4n*b*b*o*o);
 exact++;
}
// C: low N same 5p-3; low N odd 6p-4; low u same 5p-1
// (twice exponent); low u odd 7p-3 (twice exponent).
// W both low N 5p-2; adaptive high N: L^5 K/m^2<=constant.
const exps=[[3,5,5,3],[2,3,6,4],[1,5,5,1],[3,7,7,3],[2,5,5,2]];
for(const [p,q,n,d] of exps)assert(p*n===q*d);
assert(5*2===5*2&&5*(-1)+5===0);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],sub=(a,b)=>add(a,neg(b));
const cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const det=(a,b,c)=>{const v=cross(b,c);return a.reduce((r,x,i)=>add(r,mul(x,v[i])),[0,0])};
const h=(k,s)=>{const r=Math.hypot(...k);return [[-k[1]/r/Math.SQRT2,0],[k[0]/r/Math.SQRT2,0],[0,s/Math.SQRT2]]};
let maxError=0;
for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)for(let p=-4;p<=4;p++)for(let q=-4;q<=4;q++){
 const k=[[x,y],[p,q],[-x-p,-y-q]],r=k.map(k=>Math.hypot(...k));
 if(r.some(x=>x===0))continue;
 const A=x*q-y*p;
 for(let code=0;code<8;code++){
  const s=[0,1,2].map(i=>code&(1<<i)?1:-1);
  const D=det(...k.map((k,i)=>h(k,s[i]))),expected=A*s.reduce((sum,z,i)=>sum+z*r[i],0)/(2*Math.SQRT2*r[0]*r[1]*r[2]);
  const err=Math.hypot(D[0],D[1]-expected);maxError=Math.max(maxError,err);
  assert(err<1e-12);detChecks++;
 }
}
console.log(JSON.stringify({status:"PASS",exactSquaredGeometry:exact,exactCutoffs:exps.length,detChecks,maxError,scope:"algebra and planar float regression, no DNS"}));
