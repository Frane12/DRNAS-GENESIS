// Rational arithmetic gate for identities and neutral-shell bounds.
// Scalar components suffice for the completed square (sum over vector real/imag parts).
import assert from "node:assert/strict";
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const k=gcd(n,d);this.n=n/k;this.d=d/k}
 add(y){return new Q(this.n*y.d+y.n*this.d,this.d*y.d)}
 sub(y){return this.add(y.neg())}
 neg(){return new Q(-this.n,this.d)}
 mul(y){return new Q(this.n*y.n,this.d*y.d)}
 div(y){return new Q(this.n*y.d,this.d*y.n)}
 sq(){return this.mul(this)}
 le(y){return this.n*y.d<=y.n*this.d}
 eq(y){return this.n===y.n&&this.d===y.d}
}
const q=(n,d=1)=>new Q(n,d),zero=q(0),one=q(1),two=q(2);
let count=0,pure=0;
for(let t=1;t<=512;t++){
 const signs=t%5===0?[1,1,1,1]:[1,-1,1,-1];
 const r=[1,2,3,4].map((x,i)=>q(1+(t*(i+3)+i*7)%29,3));
 const m=r.map((_,i)=>q(1+(t+i*5)%11,7)),x=r.map((r,i)=>r.mul(q(signs[i])));
 const sum=(f)=>r.reduce((n,r,i)=>n.add(m[i].mul(f(r,i))),zero);
 const U=sum(()=>one),C=sum(r=>r),Z=sum(r=>r.sq()),h=sum((r,i)=>x[i]),Zh=sum((r,i)=>x[i].mul(r));
 const den=Z.sub(h.sq().div(U));
 if(den.eq(zero))continue;
 const cov=Zh.sub(h.mul(C).div(U)),eta=cov.div(den),gamma=C.sub(eta.mul(h)).div(U);
 const res=sum((r,i)=>r.sub(gamma).sub(eta.mul(x[i])).sq());
 const expected=Z.sub(C.sq().div(U)).sub(cov.sq().div(den));
 assert(res.eq(expected));assert(zero.le(res));assert(res.le(Z.sub(C.sq().div(U))));
 if(signs.every(s=>s===1)){assert(res.eq(zero));pure++;}
 else {
  const part=(s,j)=>sum((r,i)=>signs[i]===s?(j===0?one:j===1?r:r.sq()):zero);
  const Up=part(1,0),Um=part(-1,0),Cp=part(1,1),Cm=part(-1,1);
  const ap=Cp.div(Up),am=Cm.div(Um),Vp=part(1,2).sub(Cp.sq().div(Up)),Vm=part(-1,2).sub(Cm.sq().div(Um));
  const gp=two.mul(ap).mul(am).div(ap.add(am)),ep=ap.sub(am).div(ap.add(am));
  const fit=sum((r,i)=>r.sub(gp).sub(ep.mul(x[i])).sq());
  const upper=q(4).mul(am.sq().mul(Vp).add(ap.sq().mul(Vm))).div(ap.add(am).sq());
  assert(fit.eq(upper));assert(res.le(upper));
 }
 count++;
}
console.log(JSON.stringify({status:"PASS",count,pure,scope:"exact rational regression only"}));
