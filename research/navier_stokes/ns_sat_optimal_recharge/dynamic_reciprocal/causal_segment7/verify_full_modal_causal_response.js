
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



const unit=()=>{const p=int(),q=int(), den=R(1).add(p.mul(p)).add(q.mul(q));return [p.mul(2).div(den),q.mul(2).div(den),R(1).sub(p.mul(p)).sub(q.mul(q)).div(den)]};
const I=(i,j)=>R(i===j?1:0);
const matvec=(A,v)=>A.map(a=>dot(a,v));
const sub=(a,b)=>a.map((v,i)=>R(v).sub(b[i]));
const msolve=(A,b)=>{
 let rows=A.map((row,i)=>[...row,b[i]]);
 for(let j=0;j<3;j++){
   let k=j;while(!rows[k][j].n)k++;
   [rows[j],rows[k]]=[rows[k],rows[j]];
   const p=rows[j][j];rows[j]=rows[j].map(v=>v.div(p));
   for(let i=0;i<3;i++)if(i!==j){const t=rows[i][j];rows[i]=rows[i].map((v,k)=>v.sub(t.mul(rows[j][k])))}
 }
 return rows.map(row=>row[3]);
};

const matmul=(A,B)=>A.map(row=>[0,1,2].map(j=>dot(row,B.map(r=>r[j]))));
const mt=A=>A[0].map((x,j)=>A.map(r=>r[j]));
const madd=(A,B)=>A.map((row,j)=>row.map((v,k)=>v.add(B[j][k])));
const mscale=(A,c)=>A.map(row=>scale(row,c));
const frob=(A,B)=>sum(A.map((row,j)=>dot(row,B[j])));




const eq=(a,b)=>assert.equal(a.sub(b).n,0n);
const outer=(a,b)=>a.map(x=>scale(b,x));
for(let i=0;i<512;i++){
  const k=[int(),int(),int()], z=[int(),int(),int()];
  const u=[k[1].mul(z[2]).sub(k[2].mul(z[1])),k[2].mul(z[0]).sub(k[0].mul(z[2])),k[0].mul(z[1]).sub(k[1].mul(z[0]))];
  const G=outer(u,k), S=mscale(madd(G,mt(G)),R(1).div(2)), O=mscale(madd(G,mscale(mt(G),-1)),R(1).div(2));
  eq(frob(S,S),dot(k,k).mul(dot(u,u)).div(2));eq(frob(O,O),frob(S,S));
  eq(frob(S,outer(k,k)),R(0));eq(frob(O,outer(k,k)),R(0));eq(frob(S,O),R(0));
  let stock=pos(), initial=stock, feeds=R(0), visc=R(0), moving=R(0), positive=R(0), absolute=R(0);
  for(let j=0;j<7;j++){
    const source=int();feeds=feeds.add(source);if(source.n>0n)positive=positive.add(source);
    absolute=absolute.add(source.n<0n?source.neg():source);
    stock=stock.add(source);
    const a=pos(),b=pos(),survival=R(1).div(R(1).add(pos()));
    const V=R(1).sub(survival).mul(a).div(a.add(b));
    const B=R(1).sub(survival).mul(b).div(a.add(b));
    eq(survival.add(V).add(B),R(1));
    visc=visc.add(V.mul(stock));moving=moving.add(B.mul(stock));stock=stock.mul(survival);
  }
  eq(stock.add(visc).add(moving),initial.add(feeds));
  assert(stock.le(initial.add(positive)));
  assert(feeds.le(absolute));
}
console.log("512 exact Fourier strain/rotation/pressure and signed causal impulse ledger regressions passed.");
