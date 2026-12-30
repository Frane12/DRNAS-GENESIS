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
let count={regression:0,gram:0,tangent:0,width:0,twoShell:0};
const det3=(a,b,c)=>a[0].mul(b[1].mul(c[2]).sub(b[2].mul(c[1]))).sub(a[1].mul(b[0].mul(c[2]).sub(b[2].mul(c[0])))).add(a[2].mul(b[0].mul(c[1]).sub(b[1].mul(c[0]))));
for(let t=1;t<=64;t++){
 const v=q(t%17+1,19),a=q(t%9+1,4),alpha=one.sub(v).div(a),beta=v.sub(two.mul(alpha).mul(a));
 const x=Array.from({length:5},(_,i)=>q((i-2)*(t%5+1)+((t%3)-1),7));
 const f=x.map(z=>alpha.mul(z.sq()).add(beta.mul(z.n<0n?z.neg():z)));
 const mass=x.map((_,i)=>q(1+(t+i*3)%11,7));
 const sum=fn=>x.reduce((acc,z,i)=>acc.add(mass[i].mul(fn(z,i))),zero);
 const m=sum(()=>one),mx=sum(z=>z),mxx=sum(z=>z.sq()),mf=sum((z,i)=>f[i]),mxf=sum((z,i)=>z.mul(f[i])),mff=sum((z,i)=>f[i].sq());
 const den=m.mul(mxx).sub(mx.sq());
 assert(zero.le(den)&&!zero.eq(den));
 const eta=m.mul(mxf).sub(mx.mul(mf)).div(den),gamma=mf.sub(eta.mul(mx)).div(m);
 const residual=(z,i)=>f[i].sub(gamma).sub(eta.mul(z));
 assert(sum(residual).eq(zero));assert(sum((z,i)=>z.mul(residual(z,i))).eq(zero));
 const opt=sum((z,i)=>residual(z,i).sq()),old=sum((z,i)=>f[i].sub(alpha.mul(a.sq()).add(beta.mul(a))).sq());
 assert(zero.le(opt)&&opt.le(old));count.regression++;
 const gram=det3([m,mx,mf],[mx,mxx,mxf],[mf,mxf,mff]);
 assert(opt.eq(gram.div(den)));
 let triple=zero,pair=zero;
 for(let i=0;i<x.length;i++)for(let j=0;j<x.length;j++){
  pair=pair.add(mass[i].mul(mass[j]).mul(x[i].sub(x[j]).sq()));
  for(let k=0;k<x.length;k++){
   const d=det3([one,x[i],f[i]],[one,x[j],f[j]],[one,x[k],f[k]]);
   triple=triple.add(mass[i].mul(mass[j]).mul(mass[k]).mul(d.sq()));
  }
 }
 assert(opt.eq(triple.div(q(3).mul(pair))));count.gram++;
}
for(let vi=1;vi<24;vi++)for(let ai=1;ai<=8;ai++){
 const v=q(vi,24),a=q(ai,3),alpha=one.sub(v).div(a),beta=v.sub(two.mul(alpha).mul(a)),g=q(13,17);
 const b=r=>r.mul(alpha.mul(r).add(v).mul(r.sub(a).sq()).add(v.sq().mul(a.sq())));
 const w=r=>alpha.mul(r.sq()).add(beta.mul(r));
 for(const s of [-1,1])for(let ri=1;ri<65;ri++){
  const r=q(ri,12),delta=r.sub(a),gamma=alpha.mul(a.sq()).neg(),eta=q(s).mul(v);
  const pos=w(r).sub(gamma).sub(eta.mul(q(s)).mul(r)),neg=w(r).sub(gamma).sub(eta.mul(q(-s)).mul(r));
  assert(pos.eq(alpha.mul(delta.sq())));assert(neg.eq(pos.add(two.mul(v).mul(r))));count.tangent++;
  if(r.le(two.mul(a))){
    const F=g.mul(r.sq().mul(r)).mul(pos.sq()).div(b(r));
    assert(F.le(two.mul(g).mul(delta.sq())));
    assert(F.le(q(4).mul(g).mul(alpha.sq()).mul(delta.sq().sq()).div(v.sq())));count.width++;
  }
  const r2=q(ri%13+1,5),gamma2=alpha.mul(a).mul(r2).neg(),eta2=q(s).mul(alpha.mul(a.add(r2)).add(beta));
  const other=w(r).sub(gamma2).sub(eta2.mul(q(-s)).mul(r)),same=w(r).sub(gamma2).sub(eta2.mul(q(s)).mul(r));
  assert(same.eq(alpha.mul(r.sub(a)).mul(r.sub(r2))));
  assert(other.eq(alpha.mul(r.add(a)).mul(r.add(r2)).add(two.mul(beta).mul(r))));
  if(r.le(two.mul(a)))assert(g.mul(r.sq().mul(r)).mul(same.sq()).div(b(r)).le(two.mul(g).mul(r.sub(r2).sq())));
  count.twoShell++;
 }
}
console.log(JSON.stringify({status:"PASS",count,scope:"algebra only, no DNS or continuum certification"}));
