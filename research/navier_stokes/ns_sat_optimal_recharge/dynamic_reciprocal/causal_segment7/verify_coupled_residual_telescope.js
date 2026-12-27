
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
  const rho=pos(), beta=i%4===0?R(0):pos(), r3=rho.mul(rho).mul(rho), M=R(1).add(beta).div(r3), Bp=M.sub(R(1).div(r3)), k=R(1).div(4), fac=R(1).add(k);
  const gamma=pos(), gammaDot=pos(), chi=pos(), chiDot=int(), J=pos(), Jdot=int(), q=beta.n===0n?pos().neg():int();
  const Mdot=beta.n===0n?q.mul(-3).div(r3.mul(rho)):R(0);
  const Bdot=Mdot.add(q.mul(3).div(r3.mul(rho)));
  const historyForce=fac.mul(chi.mul(gamma).mul(Bp.mul(Jdot).add(Mdot.mul(J))).add(chiDot.mul(gamma).mul(Bp).mul(J)));
  const fullDerivative=fac.mul(chiDot.mul(gamma).mul(Bp).mul(J).add(chi.mul(gammaDot).mul(Bp).mul(J)).add(chi.mul(gamma).mul(Bdot.mul(J).add(Bp.mul(Jdot)))));
  const interface=fac.mul(chi).mul(gammaDot).mul(Bp).mul(J), separation=fac.mul(chi).mul(gamma).mul(q).mul(3).mul(J).div(r3.mul(rho));
  assert.equal(historyForce.sub(fullDerivative.sub(interface).sub(separation)).n,0n);
  assert(R(0).le(interface));
  const r=pos(),s=pos(),U=scale(unit(),r),V=scale(unit(),s),n=unit(),d=sub(U,V),H=sub(scale(U,r),scale(V,s)),w=r.add(s).div(2);
  const K0=Array.from({length:3},(_,j)=>Array.from({length:3},(_,k2)=>I(j,k2).mul(k).add(n[j].mul(n[k2]).mul(3)).div(r3)));
  const Ktilde=K0.map((row,j)=>row.map((v,k2)=>v.add(I(j,k2).mul(fac).mul(Bp))));
  const full=dot(H,matvec(Ktilde,d)), cur=dot(H,matvec(K0,d)), mem=fac.mul(Bp).mul(dot(H,d));
  assert.equal(full.sub(cur.add(mem)).n,0n);
  assert(w.mul(dot(d,d)).div(r3.mul(8)).le(cur));assert(R(0).le(mem));
  const a=pos(),v=pos();
  // R_j^{1/6}=x on a geometric subsequence, K_j~x^-1:
  // R_j K_j^5=x, R_j^2 K_j^4=x^8, so the two source sums are finite.
  const x=new Q(1n,2n**BigInt(i%24)),Rj=x.mul(x).mul(x).mul(x).mul(x).mul(x),Kj=R(1).div(x);
  assert.equal(Rj.mul(Kj).mul(Kj).mul(Kj).mul(Kj).mul(Kj).sub(x).n,0n);
}
console.log("512 exact memory telescope, current coercivity, and increasing-cutoff power checks passed");
