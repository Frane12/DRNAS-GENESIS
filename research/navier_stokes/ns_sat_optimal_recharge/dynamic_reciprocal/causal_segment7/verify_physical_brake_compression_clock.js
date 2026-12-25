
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
const Id=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>R(i===j?1:0)));
const F=(r,W)=>r.mul(r).mul(r).div(r.add(W));
const Fp=(r,W)=>r.mul(r).mul(r.mul(2).add(W.mul(3))).div(r.add(W).mul(r.add(W)));
const e=(r,W)=>r.mul(r).div(r.add(W));

for(let i=0;i<512;i++){
  const r=pos(),g0=pos(),s=r.add(g0),rho=pos(),W=pos(),dr=int(),ds=int(),gDot=ds.sub(dr),q=g0.neg(),b=g0.div(rho);
  const C=F(s,W).sub(F(r,W)).div(g0),CDot=Fp(s,W).mul(ds).sub(Fp(r,W).mul(dr)).sub(C.mul(gDot)).div(g0);
  const J=C.mul(g0).mul(g0),Jdot=CDot.mul(g0).mul(g0).add(C.mul(g0).mul(gDot).mul(2));
  const k=R(13).div(4).div(rho.mul(rho).mul(rho)),stock=k.mul(J),stockDot=k.mul(Jdot.add(J.mul(b).mul(3)));
  const response=dr.sub(ds).div(rho),Db=b.mul(b).sub(response),Rratio=response.div(b.mul(b)),Cnorm=CDot.div(C);
  eq(stockDot.div(stock),b.mul(3).sub(response.div(b).mul(2)).add(Cnorm));
  eq(stockDot.div(stock),b.add(Db.div(b).mul(2)).add(Cnorm));
  eq(stockDot.div(stock),b.mul(R(3).sub(Rratio.mul(2)).add(Cnorm.div(b))));
  const threshold=R(3).div(2).add(Cnorm.div(b.mul(2)));
  assert(stockDot.le(R(0))===threshold.le(Rratio));
  const amp=C.mul(b).mul(b).mul(R(13).div(4));
  eq(amp,rho.mul(stock));
  const ampDot=CDot.mul(b).mul(b).add(C.mul(b).mul(Db).mul(2)).mul(R(13).div(4));
  eq(stockDot.div(stock),ampDot.div(amp).add(b));
}
console.log("512 exact paired axial material compression-clock, normalized brake threshold and amplitude factor identities passed.");
