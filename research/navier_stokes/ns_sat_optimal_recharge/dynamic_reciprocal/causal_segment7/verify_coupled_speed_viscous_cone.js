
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
const Dh=(r,n)=>mscale(madd(Id,outer(n,n)),r);
const D2h=(n,v)=>plus(scale(v,dot(n,v).mul(2)),scale(n,dot(v,v).sub(dot(n,v).mul(dot(n,v)))));
const near=(axis)=>{let p=int().div(10000),q=int().div(10000),den=R(1).add(p.mul(p)).add(q.mul(q));let v=[R(1).sub(p.mul(p)).sub(q.mul(q)).div(den),p.mul(2).div(den),q.mul(2).div(den)];if(axis===1)v=[v[1],v[0],v[2]];return v;};
const K=madd(mscale(Id,R(1).div(4)),mscale(outer([R(1),R(0),R(0)],[R(1),R(0),R(0)]),3));
for(let i=0;i<512;i++){
  const n=near(i%2),v=scale(near(i%2),-1),r=pos(),s=r.mul(R(1).add(int().div(10000))),w=r.add(s).div(2);
  const U=scale(n,r),V=scale(v,s),d=sub(U,V),kd=matvec(K,d),ksq=dot(kd,kd);
  const a=[int(),int(),int()],b=[int(),int(),int()],D=sub(a,b),m=scale(plus(a,b),R(1).div(2));
  const A=Dh(r,n),B=Dh(s,v),P=mscale(madd(A,B),R(1).div(2)),C=madd(A,mscale(B,-1)),KC=matmul(K,C);
  const KP=matmul(K,P),S=mscale(madd(KP,mt(KP)),R(1).div(2)),bm=matvec(KC,m);
  const z=plus(D,scale(msolve(S,bm),R(1).div(2)));
  const curvature=dot(sub(D2h(n,a),D2h(v,b)),kd);
  const loss=dot(bm,msolve(S,bm)).div(2);
  const direct=dot(D,matvec(K,sub(matvec(A,a),matvec(B,b)))).mul(2).add(curvature);
  const square=dot(z,matvec(S,z)).mul(2);
  eq(direct,square.add(curvature).sub(loss));
  const ku=dot(n,kd),kv=dot(v,kd).neg();
  assert(ku.n>0n&&kv.n>0n);
  assert(ksq.mul(16).le(ku.mul(ku).mul(25)));
  assert(ksq.mul(16).le(kv.mul(kv).mul(25)));
  const kcf=frob(KC,KC),rhs=w.div(10);
  assert(kcf.mul(kcf).le(rhs.mul(rhs).mul(ksq)));
  assert(R(0).le(curvature.sub(loss)));
  assert(square.le(direct));
  eq(dot(Dh(r,n).map(row=>dot(row,U)),kd),dot(scale(U,r.mul(2)),kd));
}
console.log("512 exact strong antiparallel-cone Hessian square/curvature and endpoint homogeneity regressions passed.");
