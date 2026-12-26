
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
for(let i=0;i<512;i++){
  const r=pos(),s=pos(),ux=unit(),vx=unit(),U=scale(ux,r),V=scale(vx,s),n=unit();
  const d=sub(U,V), dh=sub(scale(U,r),scale(V,s)), w=r.add(s).div(2), dr=r.sub(s), dd=dot(d,d);
  assert.equal(dot(dh,d).sub(w.mul(dd.add(dr.mul(dr)))).n,0n);
  assert(R(0).le(dot(dh,n).mul(dot(n,d)).add(w.mul(dd).div(24))));
  const beta=i%4===0?R(0):pos(),rho=pos(),rho3=rho.mul(rho).mul(rho),M=R(1).add(beta).div(rho3),kappa=R(1).div(4);
  const K=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>I(j,k).mul(beta.div(rho3).add(kappa.mul(M))).add(n[j].mul(n[k]).mul(3).div(rho3))));
  const stock=dot(dh,matvec(K,d));
  const lower=w.mul(dd).mul(R(1).div(8).add(beta.mul(5).div(4))).div(rho3);
  assert(lower.le(stock));assert(R(0).le(stock));
  const DU=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>r.mul(I(j,k).add(ux[j].mul(ux[k])))));
  const DV=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>s.mul(I(j,k).add(vx[j].mul(vx[k])))));
  const P=DU.map((row,j)=>row.map((v,k)=>v.add(DV[j][k]).div(2))), C=DU.map((row,j)=>row.map((v,k)=>v.sub(DV[j][k])));
  const KP=K.map(row=>[0,1,2].map(j=>dot(row,P.map(r=>r[j]))));
  const B=KP.map((row,j)=>row.map((v,k)=>v.add(KP[k][j]).div(2)));
  const dj=[int(),int(),int()],mj=[int(),int(),int()], Mj=int();
  assert(w.mul(dot(dj,matvec(K,dj))).div(2).le(dot(dj,matvec(B,dj))));
  const Cm=matvec(C,mj), hj=plus(matvec(P,dj),Cm), mem=R(1).add(kappa).mul(Mj);
  const G=dot(dj,matvec(K,hj)).mul(2).add(mem.mul(dot(hj,d).add(dot(dh,dj))));
  const bj=plus(matvec(K,Cm),scale(plus(matvec(P,d),dh),mem.div(2)));
  const solve=msolve(B,bj), z=plus(dj,scale(solve,R(1).div(2)));
  const split=dot(z,matvec(B,z)).mul(2).sub(dot(bj,solve).div(2)).add(mem.mul(dot(d,Cm)));
  assert.equal(G.sub(split).n,0n);
}
console.log("512 exact paired rational speed-geometry positivity, coercivity and mixed-gradient square regressions passed");
