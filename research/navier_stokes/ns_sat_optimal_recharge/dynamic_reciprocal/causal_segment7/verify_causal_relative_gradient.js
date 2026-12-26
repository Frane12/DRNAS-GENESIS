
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
for(let i=0;i<512;i++){
 const U=mat(),V=mat(),D=msub(U,V),M=mscale(madd(U,V),R(1).div(2)),S=sym(M),O=skew(M),P=mat(),G=mat();
 eq(frob(D,msub(matmul(U,U),matmul(V,V))),frob(D,madd(matmul(M,D),matmul(D,M))));
 eq(frob(D,madd(matmul(O,D),matmul(D,O))),R(0));
 eq(frob(D,madd(matmul(M,D),matmul(D,M))),frob(S,madd(matmul(D,mt(D)),matmul(mt(D),D))));
 const X=sym(D),Y=skew(D),cross=madd(matmul(O,Y),matmul(Y,O)),rotCross=madd(matmul(X,O),matmul(O,X));
 eq(frob(X,cross).neg().sub(frob(Y,rotCross)),R(0));
 const sProd=frob(X,madd(matmul(S,X),matmul(X,S))).neg().sub(frob(X,cross));
 const oProd=frob(Y,madd(matmul(S,Y),matmul(Y,S))).neg().sub(frob(Y,rotCross));
 eq(sProd.add(oProd),frob(D,madd(matmul(M,D),matmul(D,M))).neg());
 // Derivative of Frobenius gradient stock; split actual pressure, deformation, diffusion.
 const nu=pos(),dD=madd(mscale(madd(msub(matmul(U,U),matmul(V,V)),P),R(-1)),mscale(G,nu));
 eq(frob(D,dD),frob(D,msub(matmul(U,U),matmul(V,V))).neg().sub(frob(D,P)).add(nu.mul(frob(D,G))));
 // Full variable-cap Hessian, its curvature cancellation and material transfer.
 const B=pos(),K=pos(),p=int(),q=int(),den=B.add(K),den3=den.mul(den).mul(den);
 const fBB=K.mul(K).mul(-2).div(den3),fBK=B.mul(K).mul(2).div(den3),fKK=B.mul(B).mul(-2).div(den3);
 eq(fBB.mul(p.mul(p)).add(fBK.mul(p.mul(q)).mul(2)).add(fKK.mul(q.mul(q))),
 K.mul(p).sub(B.mul(q)).mul(K.mul(p).sub(B.mul(q))).mul(-2).div(den3));
 // Full derivative of completed square including inverse-matrix loss.
 const A=mat(),W=madd(matmul(mt(A),A),[[R(1),R(0),R(0)],[R(0),R(1),R(0)],[R(0),R(0),R(1)]]),dW=sym(mat()),l=[int(),int(),int()],dl=[int(),int(),int()],v=[int(),int(),int()],dv=[int(),int(),int()];
 const x=msolve(W,l),dx=msolve(W,sub(dl,matvec(dW,x))),z=plus(v,scale(x,R(1).div(2))),dz=plus(dv,scale(dx,R(1).div(2)));
 const DQ=dot(z,matvec(W,dz)).mul(4).add(dot(z,matvec(dW,z)).mul(2));
 const DL=dot(x,dl).sub(dot(x,matvec(dW,x)).div(2));
 const direct=dot(v,matvec(W,dv)).mul(4).add(dot(v,matvec(dW,v)).mul(2)).add(dot(dv,l).mul(2)).add(dot(v,dl).mul(2));
 eq(DQ.sub(DL),direct);
}
console.log("512 exact relative-gradient deformation/rotation, variable cap curvature and differentiated square checks passed");
