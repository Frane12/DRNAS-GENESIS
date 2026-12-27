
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
const cap=(r,W)=>r.mul(W).div(r.add(W));
const excess=(r,W)=>r.mul(r).div(r.add(W));
const transfer=(r,W)=>W.mul(r).mul(r).div(r.add(W).mul(r.add(W)));
const cPrime=(r,W)=>W.mul(W).div(r.add(W).mul(r.add(W)));
for(let i=0;i<512;i++){
  const n=unit(),N=unit(),M=unit(),r=pos(),s=pos(),W=pos(),W2=W.add(pos());
  const U=scale(N,r),V=scale(M,s),d=sub(U,V),K=madd(mscale(Id,R(1).div(4)),mscale(outer(n,n),3)),kd=matvec(K,d);
  const F=x=>dot(sub(scale(U,x(r)),scale(V,x(s))),kd);
  const full=F(x=>x),a=F(x=>cap(x,W)),b=F(x=>excess(x,W)),c=F(x=>transfer(x,W)),band=F(x=>cap(x,W2).sub(cap(x,W)));
  eq(a.add(b),full);
  assert(R(0).le(a)&&R(0).le(b)&&R(0).le(c)&&R(0).le(band));
  const A=madd(mscale(Id,cap(r,W)),mscale(outer(N,N),r.mul(cPrime(r,W))));
  const E=madd(mscale(Id,excess(r,W)),mscale(outer(N,N),r.mul(R(1).sub(cPrime(r,W)))));
  const H=mscale(madd(Id,outer(N,N)),r);
  assert(madd(madd(A,E),mscale(H,-1)).flat().every(x=>x.n===0n));
  eq(cap(r,W).add(excess(r,W)),r);
  eq(transfer(r,W),cap(r,W).sub(r.mul(cPrime(r,W))));
  const aU=[int(),int(),int()],aV=[int(),int(),int()];
  const AV=madd(mscale(Id,cap(s,W)),mscale(outer(M,M),s.mul(cPrime(s,W))));
  const EV=madd(mscale(Id,excess(s,W)),mscale(outer(M,M),s.mul(R(1).sub(cPrime(s,W)))));
  const source=(C,D,x)=>dot(sub(matvec(C,aU),matvec(D,aV)),kd).add(dot(sub(scale(U,x(r)),scale(V,x(s))),matvec(K,sub(aU,aV))));
  eq(source(A,AV,x=>cap(x,W)).add(source(E,EV,x=>excess(x,W))),source(H,mscale(madd(Id,outer(M,M)),s),x=>x));
}
console.log("512 exact nonnegative soft-speed split, monotone internal transfer, finite speed-band and joint force identities passed.");
