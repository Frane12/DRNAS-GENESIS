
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
  const w=pos(), beta=pos(), bj=int(), wj=int(), wjj=pos(), d=[int(),int(),int()], dj=[int(),int(),int()];
  const alpha=wj.div(w), A=[R(1).add(beta.div(3)),beta.div(3),beta.div(3)], inv=A.map(x=>R(1).div(x));
  const dAd=dot(d,mul(A,d)), dd=dot(d,d), dAi=dot(d,mul(inv,d));
  const G=wjj.mul(dAd).add(wj.mul(4).mul(dot(d,mul(A,dj)))).add(w.mul(2).mul(dot(dj,mul(A,dj))))
    .add(bj.div(3).mul(wj.mul(dd).add(w.mul(2).mul(dot(d,dj)))));
  const v=plus(plus(dj,scale(d,alpha)),scale(mul(inv,d),bj.div(6)));
  const square=w.mul(2).mul(dot(v,mul(A,v)));
  const remainder=w.mul(2).mul(alpha.mul(alpha)).mul(dAd).add(w.mul(bj.mul(bj)).mul(dAi).div(18)).add(w.mul(bj).mul(alpha).mul(dd).div(3));
  assert.equal(G.sub(square.add(wjj.mul(dAd)).sub(remainder)).n,0n);
  const upper=w.mul(2).mul(alpha.mul(alpha)).mul(dAd.add(beta.mul(dd).div(12)))
    .add(w.mul(dd).mul(bj.mul(bj)).div(beta.mul(3)));
  assert(remainder.le(upper));
}
console.log("512 exact joint Gram/speed/memory-gradient square identities and upper bounds passed");
