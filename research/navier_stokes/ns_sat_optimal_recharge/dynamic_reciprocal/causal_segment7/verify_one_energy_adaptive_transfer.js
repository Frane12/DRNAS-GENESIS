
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




function weight(s){return s.div(R(1).add(s))}
const eq=(a,b)=>assert.equal(a.sub(b).n,0n);
for(let i=0;i<512;i++){
  const p=pos(), x=pos(), Lp=pos(), nu=pos(), norm=pos();
  const vals=Array.from({length:9},(_,j)=>p.mul(x).div(4n**BigInt(j)));
  const w=vals.map(weight);
  const dw=w.map(h=>h.mul(R(1).sub(h)).mul(Lp).mul(-2));
  const b=[R(1).sub(w[0]),...w.slice(0,-1).map((h,j)=>h.sub(w[j+1])),w.at(-1)];
  const db=[dw[0].neg(),...dw.slice(0,-1).map((h,j)=>h.sub(dw[j+1])),dw.at(-1)];
  assert(b.every(h=>R(0).le(h)));
  eq(sum(b),R(1));eq(sum(db),R(0));
  for(let j=0;j<w.length;j++){
    assert(w[j].mul(w[j]).le(vals[j]));
    assert(dw[j].le(R(0)));
    eq(dw[j],vals[j].mul(Lp).mul(-2).div(R(1).add(vals[j]).mul(R(1).add(vals[j]))));
  }
  assert(sum(w).le(vals[0].mul(4).div(3)));
  const T=int(), diss=nu.mul(norm).mul(x);
  const Eprime=T.sub(diss);
  eq(sum(b.map((h,j)=>h.mul(Eprime).add(db[j].mul(norm).div(2)))),Eprime);
  eq(sum(b.map(h=>h.mul(diss))),diss);
  // One transverse vector and a parallel pressure-gradient vector.
  const k=[int(),int(),int()], a=[int(),int(),int()];
  const u=[k[1].mul(a[2]).sub(k[2].mul(a[1])),k[2].mul(a[0]).sub(k[0].mul(a[2])),k[0].mul(a[1]).sub(k[1].mul(a[0]))];
  eq(dot(u,k),R(0));
  eq(dot(scale(u,w[0]),scale(k,pos())),R(0));
}
console.log("512 rational partition, moving cutoff, viscous debit and transverse pressure regressions passed.");
