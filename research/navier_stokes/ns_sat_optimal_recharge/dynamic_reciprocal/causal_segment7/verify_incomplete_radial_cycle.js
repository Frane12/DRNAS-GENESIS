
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
const abs=a=>a.n<0n?a.neg():a;
const max=(a,b)=>a.le(b)?b:a, min=(a,b)=>a.le(b)?a:b;
const interp=(x0,x1,y0,y1,x)=>y0.add(y1.sub(y0).mul(x.sub(x0).div(x1.sub(x0))));
for(let i=0;i<512;i++){
  const k=[pos(),pos(),pos(),pos(),pos(),pos()],J=k.map(pos), k0=k[0];
  let geom=R(0),mat=R(0),layer=R(0),Q2=R(1),R2=pos(),initial=Q2.mul(R2),debit=R(0),record=R(0);
  const cuts=[R(0),...k].sort((a,b)=>a.le(b)?-1:1);
  for(let n=0;n<k.length-1;n++){
    const dk=k[n+1].sub(k[n]);geom=geom.add(dk.mul(J[n+1].add(J[n])).div(2));
    mat=mat.add(k[n+1].add(k[n]).sub(k0.mul(2)).mul(J[n+1].sub(J[n])).div(2));
    if(dk.n!==0n)for(let q=0;q<cuts.length-1;q++){
      const lo=max(cuts[q],min(k[n],k[n+1])),hi=min(cuts[q+1],max(k[n],k[n+1]));
      if(lo.le(hi)){
        let y=interp(k[n],k[n+1],J[n],J[n+1],lo).add(interp(k[n],k[n+1],J[n],J[n+1],hi)).div(2).mul(hi.sub(lo));
        if(dk.n<0n)y=y.neg();layer=layer.add(y);
      }
    }
    const qNew=Q2.add(pos()),rNew=R2.div(R(1).add(pos()));
    // product rule exact for piecewise linear Q² and R².
    debit=debit.add(Q2.add(qNew).div(2).mul(R2.sub(rNew)));
    record=record.add(R2.add(rNew).div(2).mul(qNew.sub(Q2)));
    Q2=qNew;R2=rNew;
  }
  eq(geom,layer);
  eq(geom,k.at(-1).sub(k0).mul(J.at(-1)).sub(mat));
  eq(debit,initial.sub(Q2.mul(R2)).add(record));
  assert(debit.le(initial.add(record)));
}
console.log("512 exact incomplete radial layer flags, unmatched endpoint and moving radius Stieltjes ledger regressions passed.");
