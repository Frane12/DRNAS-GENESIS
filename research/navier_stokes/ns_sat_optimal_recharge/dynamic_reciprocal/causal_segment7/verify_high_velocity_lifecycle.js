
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
for(let i=0;i<512;i++){
  const n=unit(),s=pos(),A=pos(),Ap=pos(),a=[int(),int(),int()],u=scale(n,s);
  const g=s.sub(A).n>0n?s.sub(A):R(0);
  const hi=scale(n,g),lo=sub(u,hi),P=outer(n,n),T=madd(Id,mscale(P,-1));
  const H=s.sub(A).n>0n?madd(P,mscale(T,g.div(s))):mscale(Id,0);
  const L=madd(Id,mscale(H,-1));
  const grad=[int(),int(),int()];
  eq(dot(hi,a).sub(Ap.mul(g)).add(dot(lo,a).add(Ap.mul(g))),dot(u,a));
  eq(dot(grad,matvec(H,grad)).add(dot(grad,matvec(L,grad))),dot(grad,grad));
  assert(R(0).le(dot(grad,matvec(H,grad)))&&R(0).le(dot(grad,matvec(L,grad))));
  const W=pos(),w2=W.mul(W),w3=w2.mul(W),s2=s.mul(s);
  // g_W(s)=∫_0^s (s-A)[2-2W^3/(W+A)^3] dA.
  const integral=R(1).div(s.add(W).mul(2)).add(s.add(W).div(w2.mul(2))).sub(R(1).div(W));
  eq(integral,s2.div(w2.mul(s.add(W)).mul(2)));
  eq(s2.sub(w3.mul(integral).mul(2)),s.mul(s2).div(s.add(W)));
  const f2=R(2).sub(w3.mul(2).div(A.add(W).mul(A.add(W)).mul(A.add(W))));
  assert(R(0).le(f2)&&f2.le(R(2)));
}
console.log("512 exact amplitude-level energy/gradient/cutoff partition and soft-excess layer cake regressions passed.");
