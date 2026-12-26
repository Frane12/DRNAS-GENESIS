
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
const kappa=R(1).div(4), CF=R(13).div(8), CB=CF.mul(4).mul(512);
eq(CB,R(3328));eq(CB.mul(R(27).div(128)),R(702));eq(R(1).div(16).add(R(1).div(16)).add(R(1).div(8)),R(1).div(4));
for(let i=0;i<512;i++){
  const n=unit(),d=[int(),int(),int()],H=[int(),int(),int()],rho=pos(),q=dot(n,d),J=dot(H,d),hn=dot(H,n),dperp=sub(d,scale(n,q)),K=mscale(madd(mscale(Id,kappa),mscale(outer(n,n),3)),R(1).div(rho.mul(rho).mul(rho)));
  const DK=madd(mscale(K,q.mul(-3).div(rho)),mscale(madd(outer(dperp,n),outer(n,dperp)),R(3).div(rho.mul(rho).mul(rho).mul(rho))));
  const raw=dot(H,matvec(DK,d)),T=q.mul(J).mul(6).add(dot(d,d).mul(hn).mul(3)).sub(q.mul(q).mul(hn).mul(15)).div(rho.mul(rho).mul(rho).mul(rho));
  const mod=q.mul(J).mul(-3).mul(R(1).add(kappa)).div(rho.mul(rho).mul(rho).mul(rho));
  eq(raw.sub(mod),T);
  const a=pos(),nu=pos(),x=a.mul(3).div(nu.mul(4)); // x=sqrt(A), optimum
  eq(a.mul(x.mul(x).mul(x)).sub(nu.mul(x.mul(x).mul(x).mul(x))),a.mul(a).mul(a).mul(a).mul(27).div(nu.mul(nu).mul(nu).mul(256)));
  const R0=pos(),Rcur=R0.div(2n**BigInt(rand()%21n)).div(pos().add(1));
  let sumr=R(0);for(let j=0;j<80;j++){let rj=R0.div(2n**BigInt(j));if(Rcur.mul(8).le(rj)&&rj.le(Rcur.mul(16)))sumr=sumr.add(rj.mul(rj));}
  assert(sumr.le(Rcur.mul(Rcur).mul(512)));
}
console.log("512 exact raw-minus-modified angular kernel, optimized Young constant and single Dg allocation regressions passed.");
