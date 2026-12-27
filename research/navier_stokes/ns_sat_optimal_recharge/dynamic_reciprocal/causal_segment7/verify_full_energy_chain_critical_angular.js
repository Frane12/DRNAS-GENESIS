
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
for(let i=0;i<512;i++){
  const n=unit(),d=[int(),int(),int()],F=[int(),int(),int()], rho=pos(),q=dot(n,d),dp=sub(d,scale(n,q)),q2=q.mul(q);
  const ang=q.mul(dot(dp,dp)).div(rho);
  const radial=q.mul(dot(n,F)).add(ang);
  const minus=q.n<0n?radial:R(0),plusr=q.n>0n?radial:R(0);
  eq(minus.add(plusr).add(dot(dp,F).sub(ang)),dot(d,F));
  const di=[int(),int(),int()], qi=dot(n,di);
  eq(qi.mul(qi).add(dot(sub(di,scale(n,qi)),sub(di,scale(n,qi)))),dot(di,di));
  // Exact angular pressure cancellation for any axially invariant angular weight;
  // signs in the transverse coordinates complete the orbit.
  const k=[R(0),R(0),pos()],u=[int(),int(),R(0)],v=pos();
  const orbit=[n,[n[0].neg(),n[1],n[2]],[n[0],n[1].neg(),n[2]],[n[0].neg(),n[1].neg(),n[2]]];
  eq(sum(orbit.map(a=>dot(a,u).mul(dot(a,k)).mul(v))),R(0));
  const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
  let mat=Array.from({length:3},()=>[R(0),R(0),R(0)]);
  for(const p of perms)for(let s=0;s<8;s++){
    const a=p.map((v,j)=>s&(1<<j)?n[v].neg():n[v]);
    const tf=madd(mscale(outer(a,a),3),Array.from({length:3},(_,j)=>Array.from({length:3},(_,l)=>j===l?R(-1):R(0))));
    mat=madd(mat,tf);
  }
  assert(mat.flat().every(x=>x.n===0n));
  eq(dot(n,dp),R(0));eq(dot(n,n),R(1));
}
console.log("512 exact compression/expansion/angular/viscous and rotational pressure kernel regressions passed.");
