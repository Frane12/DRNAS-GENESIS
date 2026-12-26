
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
const k=R(1).div(4);
const ff=(r,W)=>r.mul(r).mul(r).div(r.add(W));
const ffp=(r,W)=>r.mul(r).mul(r.mul(2).add(W.mul(3))).div(r.add(W).mul(r.add(W)));
const clip=(B,K)=>K.mul(B).div(K.add(B));
for(let i=0;i<512;i++){
 const r=pos(),s=r.add(pos()),W=pos(),rho=pos(),dr=int(),ds=int(),dW=int();
 const gap=s.sub(r),dg=ds.sub(dr),b=gap.div(rho),Db=dg.div(rho).add(b.mul(b));
 const Ce=ff(s,W).sub(ff(r,W)).div(gap);
 const DF=(x,dx)=>ffp(x,W).mul(dx).sub(x.mul(x).mul(x).div(x.add(W).mul(x.add(W))).mul(dW));
 const Dce=DF(s,ds).sub(DF(r,dr)).sub(Ce.mul(dg)).div(gap);
 const B=R(13).div(4).mul(Ce).mul(gap.mul(gap));
 const DB=B.mul(Dce.div(Ce).add(dg.div(gap).mul(2)));
 const A=B.div(rho.mul(rho)),S=A.div(rho);
 const DlogA=DB.div(B).add(b.mul(2)),DlogS=DB.div(B).add(b.mul(3));
 const Th=R(1).sub(Db.div(b.mul(b))),Thcrit=R(3).div(2).add(Dce.div(Ce).div(b.mul(2)));
 eq(DlogA,b.mul(2).mul(R(1).sub(Th)).add(Dce.div(Ce)));
 eq(DlogS,b.mul(2).mul(Thcrit.sub(Th)));
 eq(DlogS.sub(DlogA),b);
 const K=pos(),fc=clip(B,K),gc=B.sub(fc),fp=K.mul(K).div(K.add(B).mul(K.add(B))),gp=R(1).sub(fp);
 const fpp=fp.mul(-2).div(K.add(B)),gpp=fpp.neg();
 assert(fc.le(K));assert(fc.le(B));assert(fp.mul(B).le(fc));assert(R(0).le(fp));assert(fp.le(1));
 if(B.le(K))assert(R(1).div(4).le(fp));
 eq(fc.add(gc),B); eq(fp.add(gp),R(1)); eq(fpp.add(gpp),R(0));
 const z=int(),Hess=int(),nu=pos();
 // Weighted raw diffusion split, exact concavity debit and convex complementary credit.
 const clipped=nu.mul(fp.mul(Hess).add(fpp.mul(z.mul(z)))).neg();
 const excess=nu.mul(gp.mul(Hess).add(gpp.mul(z.mul(z)))).neg();
 eq(clipped.add(excess),nu.mul(Hess).neg());
 const materialClip=fp.mul(DB).add(b.mul(3).mul(fc));
 const materialRest=gp.mul(DB).add(b.mul(3).mul(gc));
 eq(materialClip.add(materialRest),DB.add(b.mul(3).mul(B)));
 // Arbitrary shell cutoff transport and moving speed-cap term commute with positive split.
 const chi=pos(),dchi=int(),Wtransfer=int();
 eq(chi.mul(materialClip.add(fp.mul(Wtransfer))).add(dchi.mul(fc)).add(chi.mul(materialRest.add(gp.mul(Wtransfer))).add(dchi.mul(gc))),
 chi.mul(DB.add(Wtransfer).add(b.mul(3).mul(B))).add(dchi.mul(B)));
}
console.log("512 exact amplitude-clock, positive clip/excess and diffusion/product-rule checks passed");
