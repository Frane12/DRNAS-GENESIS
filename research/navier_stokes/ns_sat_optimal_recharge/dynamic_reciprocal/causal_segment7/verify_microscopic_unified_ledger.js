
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
for(let i=0;i<512;i++){
  const r=pos(),s=pos(),ux=unit(),vx=unit(),U=scale(ux,r),V=scale(vx,s),n=unit();
  const d=sub(U,V), dh=sub(scale(U,r),scale(V,s)), beta=i%4===0?R(0):pos(),rho=pos(),rho3=rho.mul(rho).mul(rho),M=R(1).add(beta).div(rho3),kappa=R(1).div(4);
  const K=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>I(j,k).mul(beta.div(rho3).add(kappa.mul(M))).add(n[j].mul(n[k]).mul(3).div(rho3))));
  const DU=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>r.mul(I(j,k).add(ux[j].mul(ux[k])))));
  const DV=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>s.mul(I(j,k).add(vx[j].mul(vx[k])))));
  const P=mscale(madd(DU,DV),R(1).div(2)),C=madd(DU,mscale(DV,-1)), KP=matmul(K,P), S=mscale(madd(KP,mt(KP)),R(1).div(2));
  const dj=[int(),int(),int()],mj=[int(),int(),int()], Mj=int(), gamma=pos(),gj=int(), Cm=matvec(C,mj), hj=plus(matvec(P,dj),Cm), mem=R(1).add(kappa).mul(Mj);
  const G=dot(dj,matvec(K,hj)).mul(2).add(mem.mul(dot(hj,d).add(dot(dh,dj))));
  const Cgrad=dot(hj,matvec(K,d)).add(dot(dh,matvec(K,dj)));
  const Gweighted=gamma.mul(G).add(gj.mul(Cgrad));
  const b=plus(matvec(K,Cm),scale(plus(matvec(P,d),dh),mem.div(2)));
  const br=plus(scale(b,gamma),scale(plus(matvec(P,matvec(K,d)),matvec(K,dh)),gj.div(2)));
  const solve=msolve(S,br), z=plus(dj,scale(solve,R(1).div(gamma.mul(2))));
  const split=dot(z,matvec(S,z)).mul(gamma.mul(2)).sub(dot(br,solve).div(gamma.mul(2))).add(gamma.mul(mem).mul(dot(d,Cm))).add(gj.mul(dot(d,matvec(K,Cm))));
  assert.equal(Gweighted.sub(split).n,0n);
  const LU=Array.from({length:3},()=>[int(),int(),int()]),LV=Array.from({length:3},()=>[int(),int(),int()]);
  const A=mscale(madd(LU,LV),R(1).div(2)),B=madd(LU,mscale(LV,-1));
  assert.equal(frob(B,madd(matmul(A,B),matmul(B,A))).sub(frob(mscale(madd(A,mt(A)),R(1).div(2)),madd(matmul(B,mt(B)),matmul(mt(B),B)))).n,0n);
  assert.equal(frob(B,B).sub(frob(LU,LU).add(frob(LV,LV)).sub(frob(LU,LV).mul(2))).n,0n);
}
for(let n=1;n<=128;n++){
 let sumR2=R(0),sumR=R(0);
 for(let j=0;j<n;j++){const r=R(1).div(2n**BigInt(j));sumR=sumR.add(r);sumR2=sumR2.add(r.mul(r))}
 assert(sumR.le(R(2)));assert(sumR2.le(R(4).div(3)));
}
console.log("512 exact remaining masked square and microscopic Gram checks; 128 exact dyadic budget checks passed");
