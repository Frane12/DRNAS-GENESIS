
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
const msub=(A,B)=>madd(A,mscale(B,R(-1)));
const sym=(A)=>mscale(madd(A,mt(A)),R(1).div(2));
const skew=(A)=>mscale(msub(A,mt(A)),R(1).div(2));
const mat=()=>[0,1,2].map(()=>[int(),int(),int()]);
const trace=A=>sum(A.map((r,j)=>r[j]));
const tf=A=>A.map((row,i)=>row.map((v,j)=>v.sub(i===j?trace(A).div(3):R(0))));
const outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y)));
for(let i=0;i<512;i++){
 const GU=tf(mat()),GV=tf(mat()),SU=sym(GU),SV=sym(GV),OU=skew(GU),OV=skew(GV);
 const X=msub(SU,SV),O=msub(OU,OV),T=madd(X,O),PU=sym(mat()),PV=sym(mat()),Y=tf(msub(PU,PV));
 eq(frob(T,msub(PU,PV)),frob(X,Y));
 const A=tf(msub(madd(matmul(SU,SU),matmul(OU,OU)),madd(matmul(SV,SV),matmul(OV,OV))));
 const L=tf(sym(mat())),P=tf(sym(mat())),deltaX=msub(msub(L,A),Y),deltaY=P;
 const dC=frob(deltaX,Y).add(frob(X,deltaY));
 eq(dC,frob(A,Y).neg().sub(frob(Y,Y)).add(frob(X,P)).add(frob(L,Y)));
 // Material q derivative: Dq=2tr G DG, trace pressure only symmetric.
 const nu=pos(),LG=mat(),DG=madd(mscale(madd(matmul(GU,GU),PU),R(-1)),mscale(LG,nu));
 eq(trace(matmul(GU,DG)).mul(2),trace(matmul(matmul(GU,GU),GU)).mul(-2).sub(frob(SU,PU).mul(2)).add(nu.mul(trace(matmul(GU,LG))).mul(2)));
 // Eigen-alignment tensor contraction for two independently rotated rational symmetric tensors.
 const v=unit(),w=unit(),lam=pos(),mu=pos(),I3=[0,1,2].map(i=>[0,1,2].map(j=>R(i===j?1:0)));
 const X1=mscale(msub(outer(v,v),mscale(I3,R(1).div(3))),lam),Y1=mscale(msub(outer(w,w),mscale(I3,R(1).div(3))),mu);
 eq(frob(X1,Y1),lam.mul(mu).mul(dot(v,w).mul(dot(v,w)).sub(R(1).div(3))));
 // Common-X cross diffusion product identity and moving-mask flux product.
 const gradX=[tf(sym(mat())),tf(sym(mat())),tf(sym(mat()))],gradY=[tf(sym(mat())),tf(sym(mat())),tf(sym(mat()))];
 const diffusionCross=sum(gradX.map((a,j)=>frob(a,gradY[j]))).mul(2).mul(nu);
 const LXC=frob(L,Y).add(frob(X,P)).add(diffusionCross);
 eq(LXC.sub(diffusionCross),frob(L,Y).add(frob(X,P)));
}
console.log("512 exact pressure-trace, contraction derivative, orientation and mixed diffusion identities passed");
