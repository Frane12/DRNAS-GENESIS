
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
  const r=pos(),s=pos(),U=scale(unit(),r),V=scale(unit(),s),n=unit(),d=sub(U,V),H=sub(scale(U,r),scale(V,s)),rho=pos(),J=dot(H,d),q=dot(n,d),dd=dot(d,d),perp=sub(d,scale(n,q)),A=[int(),int(),int()],DJ=int();
  const Dq=dot(perp,perp).div(rho).add(dot(n,A)),q2=q.mul(q);
  if(q.n<0n){
    const b=q.neg().div(rho),Db=b.mul(b).sub(dot(perp,perp).div(rho.mul(rho))).sub(dot(n,A).div(rho));
    const scaled=DJ.mul(b.mul(b)).div(2).add(J.mul(b).mul(Db)).mul(rho.mul(rho)).add(rho.mul(q).mul(J).mul(b.mul(b)));
    const direct=DJ.mul(q2).div(2).add(J.mul(q).mul(Dq));
    assert.equal(scaled.sub(direct).n,0n);
    const angular=q.mul(dot(perp,perp)).div(rho);
    assert.equal(direct.sub(DJ.mul(q2).div(2)).sub(J.mul(q).mul(dot(n,A))).sub(J.mul(angular)).n,0n);
    const transverse=dot(perp,A).sub(angular);
    assert.equal(q.mul(Dq).add(transverse).sub(dot(d,A)).n,0n);
  }
  const qH=dot(n,H),v=q.div(rho);
  const KprevGeom=q.mul(J).mul(-3);
  const radGeom=dot(perp,perp).mul(qH).add(q.mul(dot(perp,H))).sub(q2.mul(qH).mul(3));
  assert.equal(KprevGeom.sub(radGeom).sub(q.mul(dot(perp,H)).mul(-4).sub(dot(perp,perp).mul(qH))).n,0n);
  const k=R(1).div(4),a=R(1).add(k),w=r.add(s).div(2);
  const cross=k.mul(J).add(R(3).sub(a).mul(q).mul(qH));
  assert(w.mul(dd).mul(k.sub(R(3).sub(a).div(24))).le(cross));
  // Positive decomposition of physical relative kinetic energy at radial sign crossing.
  const qm=q.n<0n?q.neg():R(0),qp=q.n>0n?q:R(0);
  assert.equal(qm.mul(qm).add(qp.mul(qp)).add(dot(perp,perp)).sub(dd).n,0n);
}
console.log("512 exact scaled compression, angular exchange, radial covariance and positivity checks passed");
