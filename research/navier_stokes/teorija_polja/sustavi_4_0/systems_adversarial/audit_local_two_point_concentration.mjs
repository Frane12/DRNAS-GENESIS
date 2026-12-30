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
let counts={pair:0,pressure:0,mismatch:0,threshold:0};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
for(let i=1;i<=1024;i++){
 const u=[i%17-8,i%23-11,i%29-14],v=[(i*3)%19-9,(i*7)%31-15,(i*5)%37-18],du=sub(u,v),m2=add(u,v);
 // Arbitrary local gradients e_x,e_y; 2[m·∇z e+du·∇r e].
 const ex=[i%5,(i*3)%7,(i*5)%9],ey=[-(i%11),(i*9)%13,(i*3)%17];
 assert(2*(dot(u,ex)+dot(v,ey))===dot(m2,add(ex,ey))+dot(du,sub(ex,ey)));counts.pair++;
 const px=[i%7,(i*5)%11,(i*9)%13],py=[i%17,(i*7)%19,(i*3)%23];
 assert(dot(du,sub(px,py))===dot(du,px)-dot(du,py));counts.pressure++;
 const X=[q(i%13-6,5),q(i%11-5,7)],Y=[q((i*3)%17-8,3),q((i*5)%19-9,11)],nu=q(7,13),theta=[q(i%17,16),one.sub(q(i%17,16))];
 const p=q(i%23-11,17),Dlo=q(i%7,3),D=X[0].sq().add(X[1].sq()).add(Dlo),Cdot=q(4).mul(p).sub(two.mul(nu).mul(D));
 let lhs=Cdot.add(nu.mul(D)).add(nu.mul(Dlo)),rhs=zero,ap=lhs,bp=zero;
 for(let s=0;s<2;s++){
  const work=X[s].mul(Y[s]),l=p.sub(work),c=two.mul(theta[s]).div(nu);
  lhs=lhs.add(nu.mul(X[s].sub(c.mul(Y[s])).sq()));
  rhs=rhs.add(q(4).mul(theta[s]).mul(l)).add(q(4).div(nu).mul(theta[s].sq()).mul(Y[s].sq()));
  const pos=zero.le(work)&&!X[s].eq(zero)?work.div(X[s]):zero,rev=zero.le(work)?zero:work.neg();
  ap=ap.add(nu.mul(X[s].sub(c.mul(pos)).sq())).add(q(4).mul(theta[s]).mul(rev));
  bp=bp.add(q(4).mul(theta[s]).mul(l)).add(q(4).div(nu).mul(theta[s].sq()).mul(pos.sq()));
 }
 assert(lhs.eq(rhs));assert(ap.eq(bp));counts.mismatch+=2;
 const M=q(i,3),E=q(i%11+1,7),c=q(5,9),L=M.div(q(8).mul(c).mul(E));
 assert(two.mul(c).mul(L).mul(E).eq(M.div(q(4))));counts.threshold++;
}
console.log(JSON.stringify({status:"PASS",counts,scope:"algebra only, no DNS"}));
