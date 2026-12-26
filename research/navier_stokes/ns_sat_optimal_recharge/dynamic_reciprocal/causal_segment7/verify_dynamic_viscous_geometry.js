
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

const e1=[R(1),R(0),R(0)],U=scale(e1,4),V=e1,d=sub(U,V),kd=matvec(K,d),zero=[R(0),R(0),R(0)],r=R(4),s=R(1);
const grads=[[R(1),R(0),R(0)],[R(0),R(-1).div(2),R(0)],[R(0),R(0),R(-1).div(2)]];
const result=sum(grads.map(b=>dot(b,matvec(K,matvec(Dh(s,e1),b))).mul(2).sub(dot(D2h(e1,b),kd))));
eq(result,R(-89).div(8));
for(let i=0;i<512;i++){
  const n=unit(),d=[int(),int(),int()],F=[int(),int(),int()],rho=pos(),q=dot(n,d),dp=sub(d,scale(n,q)),dn=scale(dp,R(1).div(rho));
  const K=mscale(madd(mscale(Id,R(1).div(4)),mscale(outer(n,n),3)),R(1).div(rho.mul(rho).mul(rho)));
  const DK=madd(mscale(K,q.mul(-3).div(rho)),mscale(madd(outer(dn,n),outer(n,dn)),R(3).div(rho.mul(rho).mul(rho))));
  const v=matvec(K,d),Dv=plus(matvec(DK,d),matvec(K,F));
  // direct differentiated v=ρ^-3(κ d+3qn)
  const Dq=dot(dn,d).add(dot(n,F));
  const DvDirect=plus(scale(v,q.mul(-3).div(rho)),scale(plus(scale(F,R(1).div(4)),plus(scale(n,Dq.mul(3)),scale(dn,q.mul(3)))),R(1).div(rho.mul(rho).mul(rho))));
  for(let j=0;j<3;j++)eq(Dv[j],DvDirect[j]);
  const nu=unit(),nv=unit(),ru=pos(),rv=pos(),u=scale(nu,ru),vv=scale(nv,rv),dv=sub(u,vv),aU=[int(),int(),int()],aV=[int(),int(),int()],fr=sub(aU,aV),sig=ru.sub(rv),chi=dot(nu,nv);
  const dru=dot(nu,aU),drv=dot(nv,aV),dsig=dru.sub(drv),dchi=dot(scale(sub(aU,scale(nu,dru)),R(1).div(ru)),nv).add(dot(nu,scale(sub(aV,scale(nv,drv)),R(1).div(rv))));
  eq(dot(dv,dv).sub(sig.mul(sig)).div(2),ru.mul(rv).mul(R(1).sub(chi)));
  eq(dot(dv,fr).sub(sig.mul(dsig)),dru.mul(rv).add(ru.mul(drv)).mul(R(1).sub(chi)).sub(ru.mul(rv).mul(dchi)));
  const N=unit(),a=[int(),int(),int()],r=pos(),DN=scale(sub(a,scale(N,dot(N,a))),R(1).div(r));
  eq(dot(N,DN),R(0));
  const k=dot(N,v),kdot=dot(DN,v).add(dot(N,Dv));
  const t=sub(v,scale(N,k)),tdot=sub(sub(Dv,scale(DN,k)),scale(N,kdot));
  eq(dot(t,tdot).mul(2),dot(v,Dv).sub(k.mul(kdot)).mul(2));
}
console.log("512 exact moving-kernel/alignment derivatives and the R3 localized axial witness G=-89/8 passed.");
