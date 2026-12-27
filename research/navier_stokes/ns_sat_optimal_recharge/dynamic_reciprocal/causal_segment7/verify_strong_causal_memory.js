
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
  const beta=pos(), B=R(1).add(beta.div(3)), v=int(), w=pos(), g=[int(),int(),int()], q=int(), rho=pos();
  // Off-record D2 beta=3(1+beta)q/rho. Normalized coefficient is half D2 log B.
  const betaDot=R(1).add(beta).mul(q).mul(3).div(rho);
  const lambda=R(1).add(beta).mul(q).div(rho.mul(B).mul(2));
  assert.equal(lambda.sub(betaDot.div(B.mul(6))).n,0n);
  // n=e1, A=diag(B,beta/3,beta/3).
  const z=[int(),int(),int()];
  const raw=w.mul(2).div(rho.mul(rho).mul(rho)).mul(dot(z,mul([B,beta.div(3),beta.div(3)],z)));
  // F_X squared = 9 B (n.z)^2/rho^2, so no irrational arithmetic needed.
  const forceSquared=B.mul(9).mul(z[0].mul(z[0])).div(rho.mul(rho));
  const split=w.mul(2).div(rho.mul(9)).mul(forceSquared).add(w.mul(beta).mul(2).mul(z[1].mul(z[1]).add(z[2].mul(z[2]))).div(rho.mul(rho).mul(rho).mul(3)));
  assert.equal(raw.sub(split).n,0n);
}
for(let i=0;i<256;i++){
  // Piecewise linear f; exact running min, never reset it at each time step.
  let f=R(0), min=R(0), a=R(0);const seg=[];
  const push=(len,v,mu)=>{if(len.n<=0n)return;seg.push({len,v,mu,a0:a});a=a.add(v.mul(len));assert(R(0).le(a))};
  for(let j=0;j<20;j++){
    const slope=int(), next=f.add(slope);
    if(slope.n<0n && next.le(min)){
      const until=f.sub(min).div(slope.neg());
      push(until,slope.mul(3),R(0));
      push(R(1).sub(until),R(0),slope.mul(-3));
    }else push(R(1),slope.mul(3),R(0));
    f=next;if(f.le(min))min=f;
    assert.equal(a.sub(f.sub(min).mul(3)).n,0n);
  }
  let distribution=R(0), reflected=R(0), action=R(0);
  for(let j=0;j<seg.length;j++){
    const s=seg[j];action=action.add(s.len.mul(s.v.mul(s.v)));
    if(j){const prev=seg[j-1];distribution=distribution.add(s.a0.mul(s.v.sub(prev.v)));reflected=reflected.add(s.a0.mul(s.mu.sub(prev.mu)))}
  }
  assert.equal(reflected.n,0n);
  const end=a.mul(seg.at(-1).v).sub(action);
  assert.equal(distribution.sub(end).n,0n);
}
console.log("512 exact gradient-normalization/cost splits and 256 no-reset reflected histories passed");
