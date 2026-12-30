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
let count={harmonic:0,young:0,zero:0,cutoff:0};
for(let dp=1;dp<=12;dp++)for(let dm=1;dm<=12;dm++)for(let pi=0;pi<=12;pi++){
 const Dp=q(dp,5),Dm=q(dm,7),D=Dp.add(Dm),p=q(pi,3),nu=q(5,11);
 const Ap=p.sq().div(Dp).add(q((dp+pi)%4,13)),Am=p.sq().div(Dm).add(q((dm+pi)%3,17));
 const S=Ap.add(Am),H=S.eq(zero)?zero:Ap.mul(Am).div(S);
 assert(p.sq().le(D.mul(H)));assert(H.le(Ap)&&H.le(Am));
 if(!S.eq(zero)){
  const theta=Am.div(S),other=one.sub(theta);
  assert(theta.sq().mul(Ap).add(other.sq().mul(Am)).eq(H));
 }else assert(p.eq(zero));
 count.harmonic++;
 assert(q(4).mul(p).sub(two.mul(nu).mul(D)).mul(nu).le(two.mul(H)));
 assert(q(4).mul(p).sub(nu.mul(D)).mul(nu).le(q(4).mul(H)));
 count.young+=2;
 if(Ap.eq(zero)||Am.eq(zero)){assert(H.eq(zero)&&p.eq(zero));count.zero++;}
 const bp=q(dp,11),bm=q(dm,13),L2=q(pi+1,7);
 if(Ap.le(L2.mul(bp))||Am.le(L2.mul(bm)))assert(H.le(L2.mul(bp.add(bm))));
 count.cutoff++;
}
console.log(JSON.stringify({status:"PASS",count,scope:"exact algebra only, no DNS"}));
