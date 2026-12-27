
const assert=require("node:assert/strict");
// Exact rational arithmetic; rotate the radial unit vector to e1.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}}
const R=x=>x instanceof Q?x:new Q(x);
const sum=x=>x.reduce((a,b)=>a.add(b),R(0));
const dot=(a,b)=>sum(a.map((x,j)=>R(x).mul(b[j])));
const mul=(a,b)=>a.map((x,j)=>R(x).mul(b[j]));
const plus=(a,b)=>a.map((x,j)=>R(x).add(b[j]));
const scale=(a,s)=>a.map(x=>R(x).mul(s));
let seed=20261225n;const rand=()=>{seed=(1103515245n*seed+12345n)%2147483648n;return seed};
const int=()=>R(rand()%19n-9n);
const pos=()=>new Q(rand()%19n+1n,rand()%13n+1n);


for(let i=0;i<512;i++){
  const s=pos(), rho=s.add(pos()), d=[int(),int(),int()], a=[int(),int(),int()], j=[int(),int(),int()], md=int(), q=d[0];
  const r2=rho.mul(rho), r3=r2.mul(rho), r4=r3.mul(rho), M=R(1).div(s.mul(s).mul(s)), B=M.sub(R(1).div(r3));
  const U=M.mul(r2).div(2).add(R(1).div(rho)).sub(R(3).div(s.mul(2)));
  const fact=M.mul(rho.sub(s).mul(rho.sub(s))).mul(rho.add(s.mul(2))).div(rho.mul(2));
  assert.equal(U.sub(fact).n,0n);assert(R(0).le(U));
  const beta=M.mul(r3).sub(1), A=[R(1).add(beta.div(3)),beta.div(3),beta.div(3)];
  const K=A.map(x=>x.mul(3).div(r3));
  assert.equal(K[0].sub(B.add(R(3).div(r3))).n,0n);assert.equal(K[1].sub(B).n,0n);
  const dd=dot(d,d), qdot=dd.sub(q.mul(q)).div(rho).add(a[0]);
  const H=dot(d,mul(K,d)), Bdot=md.add(q.mul(3).div(r4));
  const Hdot=Bdot.mul(dd).add(B.mul(2).mul(dot(d,a))).sub(q.mul(q).mul(q).mul(9).div(r4)).add(q.mul(qdot).mul(6).div(r3));
  const T=q.mul(dd).mul(3).sub(q.mul(q).mul(q).mul(5)).mul(3).div(r4);
  const Ka=dot(d,mul(K,a));
  assert.equal(Hdot.sub(md.mul(dd).add(T).add(Ka.mul(2))).n,0n);
  const LdotA=Bdot.mul(rho).mul(a[0]).add(B.mul(dot(d,a))).add(B.mul(rho).mul(j[0]));
  assert.equal(LdotA.sub(md.mul(rho).mul(a[0]).add(Ka).add(B.mul(rho).mul(j[0]))).n,0n);
  // Active closest-distance compression: s=rho, B=0, Mdot=-3q/rho^4.
  const recq=pos().neg(), mrec=recq.mul(-3).div(r4), Hrec=recq.mul(recq).mul(3).div(r3);
  assert.equal(Hrec.add(mrec.mul(rho).mul(recq)).n,0n);
  assert.equal(R(1).div(r3).mul(r2).div(2).add(R(1).div(rho)).sub(R(3).div(rho.mul(2))).n,0n);
}
console.log("512 exact potential factorization, Hessian, cubic/force and true record-reflection checks passed");
