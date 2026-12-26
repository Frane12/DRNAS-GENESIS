const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}le(b){return this.sub(b).n<=0n}}const R=x=>x instanceof Q?x:new Q(x);
let checks=0;const ck=x=>{assert(x);checks++};
for(let i=1;i<=128;i++){
 const B=new Q(i*i+1,i+2),C=new Q(3*i+4,2*i+1),B1=new Q(i-64,i+1),C1=new Q(i%9-4,i+2),s=B.add(C),f=B.mul(C).div(s),fB=C.pow(2).div(s.pow(2)),fC=B.pow(2).div(s.pow(2));
 ck(fB.mul(B).le(f));ck(f.le(C));ck(f.le(B));ck(fB.mul(B).add(fC.mul(C)).sub(f).n===0n);
 const Hbb=C.pow(2).mul(-2).div(s.pow(3)),Hbc=B.mul(C).mul(2).div(s.pow(3)),Hcc=B.pow(2).mul(-2).div(s.pow(3));
 const direct=Hbb.mul(B1.pow(2)).add(Hbc.mul(B1).mul(C1).mul(2)).add(Hcc.mul(C1.pow(2)));
 const square=C.mul(B1).sub(B.mul(C1)).pow(2).mul(-2).div(s.pow(3));
 ck(direct.sub(square).n===0n);ck(direct.le(0));
 const K=new Q(1,i),m=R(i+1),U=m.pow(2).mul(16).div(K),V=U.sub(m),F=x=>x.pow(3).div(x.add(1));
 const Be=new Q(13,4).mul(F(U).sub(F(V))).mul(U.sub(V)),Ce=K.mul(U.pow(2).add(V.pow(2)));
 ck(R(0).le(Be));ck(Be.le(Ce));ck(new Q(13,4).mul(V).mul(m.pow(2)).le(Be));
}
console.log(JSON.stringify({checks,rows:128,exact:"harmonic cap, homogeneous derivative, rank-one curvature, unbounded B relative sector"}))