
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
for(let i=0;i<512;i++){
 const x=unit(),y=unit(),a=pos(),b=pos(),X=scale(x,a),Y=scale(y,b),Rr=[int(),int(),int()],P=[int(),int(),int()];
 const DX=plus(scale(Y,-1),Rr),DY=P,c=dot(x,y),da=dot(x,DX),db=dot(y,DY),DC=dot(DX,Y).add(dot(X,DY));
 const dc=DC.div(a.mul(b)).sub(c.mul(da.div(a).add(db.div(b))));
 const tangent=dot(Rr,sub(y,scale(x,c))).div(a).add(dot(P,sub(x,scale(y,c))).div(b));
 eq(dc,tangent.sub(b.div(a).mul(R(1).sub(c.mul(c)))));
 const directDa=dot(x,scale(Y,-1)),directDC=dot(scale(Y,-1),Y);
 const dplus=directDa.mul(b).add(directDC),dminus=directDa.mul(b).sub(directDC);
 eq(dplus,b.mul(b).mul(c.add(1)).neg());eq(dminus,b.mul(b).mul(R(1).sub(c)));
 assert(dplus.le(0));assert(R(0).le(dminus));
 const fullPlus=da.mul(b).add(a.mul(db)).add(DC);
 const fullMinus=da.mul(b).add(a.mul(db)).sub(DC);
 eq(fullPlus.add(fullMinus),da.mul(b).add(a.mul(db)).mul(2));
 eq(fullPlus.sub(fullMinus),DC.mul(2));
}
console.log("512 exact pressure alignment angle and positive paired-stock material identities passed");
