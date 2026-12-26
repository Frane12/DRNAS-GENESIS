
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
const df=(n)=>{let p=1n;for(let i=BigInt(n);i>0n;i-=2n)p*=i;return p;};
const moment=(v)=>{if(v.some(x=>x%2))return R(0);return new Q(v.reduce((a,x)=>a*df(x-1),1n),df(v.reduce((a,x)=>a+x,0)+1));};
for(let i=0;i<512;i++){
  const n=unit(),d=[int(),int(),int()],F=[int(),int(),int()],rho=pos(),q=dot(n,d),dp=sub(d,scale(n,q)),v=q.div(rho);
  const Dq=dot(dp,dp).div(rho).add(dot(n,F)),Dv=Dq.div(rho).sub(q.mul(q).div(rho.mul(rho)));
  eq(Dv,dot(dp,dp).div(rho.mul(rho)).add(dot(n,F).div(rho)).sub(v.mul(v)));
  const J=pos(),DJ=int(),L=J.mul(v),V=J.mul(v).mul(v),T=J.mul(dot(dp,dp)).div(rho.mul(rho));
  eq(DJ.mul(v).add(J.mul(Dv)),DJ.mul(v).add(J.mul(dot(n,F)).div(rho)).add(T).sub(V));
  // Exact closed radial cycle for arbitrary piecewise-linear histories in k=rho^-3,J.
  const k0=pos(), ks=[k0,pos(),pos(),pos(),k0], js=ks.map(pos);
  let geom=R(0),mat=R(0);
  for(let j=0;j<ks.length-1;j++){
    geom=geom.add(js[j].add(js[j+1]).mul(ks[j+1].sub(ks[j])).div(2));
    mat=mat.add(ks[j].add(ks[j+1]).sub(k0.mul(2)).mul(js[j+1].sub(js[j])).div(2));
  }
  eq(geom,mat.neg());
  // Unweighted angular trace cancels but quadratic correlation survives.
  const x=int(),y=int(),S=[[x,R(0),R(0)],[R(0),y,R(0)],[R(0),R(0),x.add(y).neg()]],B=Array.from({length:3},()=>Array.from({length:3},int));
  const BS=mscale(madd(B,mt(B)),R(1).div(2));
  let avg=R(0),weighted=R(0);
  for(let a=0;a<3;a++)for(let b=0;b<3;b++){
    let e=[0,0,0];e[a]++;e[b]++;avg=avg.add(S[a][b].mul(moment(e)));
    for(let c=0;c<3;c++)for(let k=0;k<3;k++){
      let m=e.slice();m[c]++;m[k]++;
      weighted=weighted.add(S[a][b].mul(BS[c][k]).mul(moment(m)));
    }
  }
  eq(avg,R(0));eq(weighted,frob(S,BS).mul(2).div(15));
}
console.log("512 exact relative Riccati, radial return-cycle telescope and full-sphere fourth-moment regressions passed.");
