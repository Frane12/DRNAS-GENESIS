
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
  const rho=pos(),d=[int(),int(),int()],n=unit(),A=[int(),int(),int()],q=dot(n,d),v=q.div(rho);
  const dd=dot(d,d),perp=dd.sub(q.mul(q)),an=dot(n,A);
  const dq=perp.div(rho).add(an),dv=dq.div(rho).sub(q.mul(q).div(rho.mul(rho)));
  const rhs=perp.div(rho.mul(rho)).add(an.div(rho));
  assert.equal(dv.add(v.mul(v)).sub(rhs).n,0n);
  if(q.n<0n){
    const c=v.neg(),J=pos(),dJ=int(),actual=dJ.mul(c.mul(c)).div(2).sub(J.mul(c).mul(dv));
    const coupled=dJ.mul(c.mul(c)).div(2).add(J.mul(c).mul(c).mul(c)).sub(J.mul(c).mul(rhs));
    assert.equal(actual.sub(coupled).n,0n);
  }
  // Weighted moving annuli: interface flux and boundary-motion contribution cancel in the pair.
  const a=pos(),b=a.add(pos()),cc=b.add(pos()),fa=int(),fb=int(),fc=int(),ja=pos(),jb=pos(),jc=pos(),ad=int(),bd=int(),cd=int(),src1=int(),src2=int();
  const flux=(rad,f,j,dt)=>rad.mul(rad).mul(dt.mul(j).sub(f));
  const balance1=flux(b,fb,jb,bd).sub(flux(a,fa,ja,ad)).add(src1);
  const balance2=flux(cc,fc,jc,cd).sub(flux(b,fb,jb,bd)).add(src2);
  assert.equal(balance1.add(balance2).sub(flux(cc,fc,jc,cd).sub(flux(a,fa,ja,ad)).add(src1).add(src2)).n,0n);
}
for(let n=1;n<=128;n++){
  let sumR=R(0),sumC=R(0);
  for(let j=0;j<n;j++){
    // R_j=x^12, k_j=x^-2: R_j^(1/2) k_j^(5/2)=x.
    const x=new Q(1n,2n**BigInt(j)),pow=(v,k)=>Array.from({length:k},()=>v).reduce((a,b)=>a.mul(b),R(1));
    const halfR=pow(x,6),k=R(1).div(pow(x,2)),kHalf=R(1).div(x);
    assert.equal(halfR.mul(pow(kHalf,5)).sub(x).n,0n);
    sumC=sumC.add(x);sumR=sumR.add(halfR);
  }
  assert(sumC.le(R(2)));assert(sumR.le(R(64).div(63)));
}
console.log("512 exact radial compression and moving-interface checks; 128 exact shell-exponent partial-sum checks passed");
