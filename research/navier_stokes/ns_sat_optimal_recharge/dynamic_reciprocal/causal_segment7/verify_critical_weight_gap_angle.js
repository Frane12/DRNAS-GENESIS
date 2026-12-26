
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
  const n=unit(),N=unit(),M=unit(),r=pos(),s=r.add(pos()),W=pos();
  const U=scale(N,r),V=scale(M,s),d=sub(U,V),X=scale(plus(N,M),r.sub(s).div(2)),Y=scale(sub(N,M),r.add(s).div(2));
  for(let k=0;k<3;k++)eq(d[k],X[k].add(Y[k]));
  eq(dot(X,Y),R(0));
  const b=F(s,W).sub(F(r,W)).div(s.sub(r)),a=F(r,W).add(F(s,W)).div(r.add(s));
  const H=sub(scale(N,F(r,W)),scale(M,F(s,W)));
  for(let k=0;k<3;k++)eq(H[k],X[k].mul(b).add(Y[k].mul(a)));
  const K=madd(mscale(Id,R(1).div(4)),mscale(outer(n,n),3)),kd=matvec(K,d);
  eq(dot(H,kd),b.mul(dot(X,matvec(K,X))).add(a.mul(dot(Y,matvec(K,Y)))).add(a.add(b).mul(dot(X,matvec(K,Y)))));
  eq(dot(H,d),b.mul(s.sub(r).mul(s.sub(r))).add(e(r,W).add(e(s,W)).mul(r).mul(s).mul(R(1).sub(dot(N,M)))));
  const dr=pos().neg(),ds=pos().neg(),gap=s.sub(r),gp=ds.sub(dr),bDot=Fp(s,W).mul(ds).sub(Fp(r,W).mul(dr)).sub(b.mul(gp)).div(gap);
  assert(bDot.le(R(0)));
  const j=b.mul(gap).mul(gap),jDot=bDot.mul(gap).mul(gap).add(b.mul(gap).mul(gp).mul(2));
  if(gp.le(R(0)))assert(jDot.le(R(0)));
  eq(jDot,F(s,W).sub(F(r,W)).mul(gp).add(gap.mul(Fp(s,W).mul(ds).sub(Fp(r,W).mul(dr)))));
}
console.log("512 exact amplitude-gap, angle, anisotropic polarization and declining-endpoint secant regressions passed.");
