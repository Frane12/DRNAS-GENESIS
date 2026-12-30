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
let count={pointwise:0,shellA:0,shellA0:0,moment:0};
for(let vi=1;vi<24;vi++)for(let ai=1;ai<=8;ai++){
 const v=q(vi,24),a=q(ai,3),alpha=one.sub(v).div(a),beta=v.sub(two.mul(alpha).mul(a)),a0=one.sub(two.mul(v)).div(alpha),nu=q(7,11),g=q(13,17);
 const w=r=>alpha.mul(r.sq()).add(beta.mul(r));
 const b=r=>r.mul(alpha.mul(r).add(v).mul(r.sub(a).sq()).add(v.sq().mul(a.sq())));
 const sigma=r=>r.sub(a).mul(alpha.mul(r.sub(a)).add(v));
 for(let ri=1;ri<65;ri++){
  const r=q(ri,12),N=q(ri-32,9),u=q(ri%7-3,5),s=sigma(r),B=b(r),D=g.mul(r.sq().mul(r)).mul(s.sq()).div(B),c=q(3,4).mul(nu);
  assert(s.eq(w(r).sub(w(a))));
  assert(zero.le(B)&&!zero.eq(B));
  const before=g.mul(s.mul(u).mul(N).sub(c.mul(B).mul(u.sq())));
  const center=two.mul(s).mul(N).div(q(3).mul(nu).mul(B));
  const after=g.mul(s.sq().mul(N.sq()).div(q(3).mul(nu).mul(B)).sub(c.mul(B).mul(u.sub(center).sq())));
  assert(before.eq(after));
  count.pointwise++;
  if(r.le(two.mul(a))){
    assert(D.le(q(12).mul(g).mul(r.sub(a).sq())));count.shellA++;
    if(zero.le(a0)&&!zero.eq(a0)){assert(D.le(two.mul(g).mul(r.sub(a0).sq())));count.shellA0++;}
  }
 }
 assert(sigma(a).eq(zero));if(zero.le(a0)&&!zero.eq(a0))assert(sigma(a0).eq(zero));
}
// Independent moment identity on positive rational radial masses (algebra only).
for(let i=1;i<=16;i++)for(let j=i+1;j<=20;j++){
 const rs=[q(i,7),q(j,7)],ms=[q(3,5),q(4,5)];
 let moments=Array.from({length:5},(_,k)=>rs.reduce((sum,r,i)=>{let p=one;for(let h=0;h<k;h++)p=p.mul(r);return sum.add(ms[i].mul(p));},zero));
 const [U,C,Z,D,A]=moments,v=one.sub(C.sq().div(U.mul(Z))),a=Z.div(C),alpha=C.sq().mul(C).div(U.mul(Z.sq())),beta=one.sub(q(3).mul(C.sq().div(U.mul(Z))));
 const lhs=rs.reduce((sum,r,i)=>{
  const weight=r.mul(alpha.mul(r).add(v).mul(r.sub(a).sq()).add(v.sq().mul(a.sq())));
  return sum.add(ms[i].mul(weight));
 },zero);
 const rhs=alpha.mul(A.add(Z.sq().div(U))).add(beta.mul(D));
 assert(lhs.eq(rhs));count.moment++;
}
console.log(JSON.stringify({status:"PASS",count,scope:"algebra only, no DNS or continuum certification"}));
