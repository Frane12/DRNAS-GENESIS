// Exact rational regression for raw pressure event derivative/conditioning.
// Full NS tangent and certified error bounds are analytic in the companion note;
// this test independently checks their algebra, not PDE existence.
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=(a,b)=>b?g(b,a%b):(a<0n?-a:a),v=g(n,d);this.n=n/v;this.d=d/v}
 add(b){b=toQ(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
 sub(b){b=toQ(b);return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
 mul(b){b=toQ(b);return new Q(this.n*b.n,this.d*b.d)}
 div(b){b=toQ(b);return new Q(this.n*b.d,this.d*b.n)}
 neg(){return new Q(-this.n,this.d)}
 abs(){return this.n<0n?this.neg():this}
 eq(b){b=toQ(b);return this.n===b.n&&this.d===b.d}
 le(b){b=toQ(b);return this.n*b.d<=b.n*this.d}
}
const toQ=x=>x instanceof Q?x:new Q(x);
const q=(n,d=1)=>new Q(n,d);

const Z=[q(0),q(0)],I=[q(0),q(1)],zz=[Z,Z,Z];
const cadd=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],cs=(a,b)=>a.map(x=>x.mul(b)),cm=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],cz=a=>a[0].eq(0)&&a[1].eq(0),ca=a=>a[0].abs().add(a[1].abs()),key=k=>k.join(","),sum=a=>a.reduce(cadd,Z),dot=(k,v)=>sum(v.map((x,j)=>cs(x,k[j]))),norm=k=>k.reduce((a,b)=>a+b*b,0),radius=k=>k.reduce((a,b)=>a+Math.abs(b),0);
function addmode(M,k,v){let a=M.get(key(k))?.v||zz;let b=a.map((z,j)=>cadd(z,v[j]));if(b.every(cz))M.delete(key(k));else M.set(key(k),{k,v:b});}
function plus(A,B,sign=1){let R=new Map();for(let {k,v} of A.values())addmode(R,k,v);for(let {k,v} of B.values())addmode(R,k,v.map(z=>cs(z,sign)));return R}
function initial(){let o=new Map(),abc=[-1,-1,-1,-1],h=-1;
for(let ax of [1,2]){let b=abc[(ax-1)*2],c=abc[(ax-1)*2+1];for(let m of [-1,0,1])for(let s of [-1,1]){let k=[m,0,0];k[ax]=s;let v=[m===0?[q(1),q(0)]:[q(b,4),q(-m*c,4)],Z,Z];v[ax]=cs(v[0],-m*s);addmode(o,k,v)}}
for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1]){let k=[m,i,j],v=[[q(0),q(-m*h,8)],[q(0),q(i*h,16)],[q(0),q(j*h,16)]];addmode(o,k,v)}
return o}
function proj(M){let o=new Map();for(let {k,v} of M.values()){let kk=norm(k),a=dot(k,v),vv=v.map((z,i)=>kk?cadd(z,cs(a,q(-k[i],kk))):z);if(!cz(dot(k,vv)))throw Error('not solenoidal');addmode(o,k,vv)}return o}
function raw(A,B){let o=new Map();for(let {k,v:U} of A.values())for(let {k:l,v:V} of B.values()){let m=k.map((a,i)=>a+l[i]),g=cm(cs(I,-1),dot(l,U));if(!cz(g))addmode(o,m,V.map(v=>cm(g,v)))}return o}
function nonlin(A,B){return proj(raw(A,B))}
function diff(A,nu){let o=new Map();for(let {k,v} of A.values())addmode(o,k,v.map(z=>cs(z,nu.mul(-norm(k)))));return o}
const eq=(a,b)=>plus(a,b,-1).size===0;
let u0=initial(),nu=q(1,1000);if(!eq(u0,proj(u0)))throw Error('bad initial');for(let {k,v} of u0.values()){let w=u0.get(key(k.map(x=>-x)))?.v;if(!w||v.some((z,i)=>!z[0].eq(w[i][0])||!z[1].eq(w[i][1].neg())))throw Error('bad reality');}
let n0=nonlin(u0,u0),a1=plus(n0,diff(u0,nu)),r1=plus(plus(nonlin(u0,a1),nonlin(a1,u0)),diff(a1,nu)),r2=nonlin(a1,a1);
if(plus(a1,plus(n0,diff(u0,nu)),-1).size!==0)throw Error('r0 nonzero');
// residual is negative r1 and r2; norms unchanged. Exact all generated outputs retained.
const fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
const pow=(x,n)=>{let r=q(1);for(let i=0;i<n;i++)r=r.mul(x);return r};
function expu(x){if(x.n<0n)throw Error('negative');if(q(1).le(x)){let y=expu(x.div(2));return y.mul(y)}let a=q(0);for(let j=0;j<=16;j++)a=a.add(pow(x,j).div(new Q(fac(j))));return a.add(pow(x,17).div(new Q(fac(17))).div(q(1).sub(x.div(18))))}
function moment(M,j,sig=q(0)){let a=q(0);for(let {k,v} of M.values()){let r=radius(k),w=expu(sig.mul(r)).mul(BigInt(r)**BigInt(j));a=a.add(v.map(ca).reduce((a,b)=>a.add(b),q(0)).mul(w))}return a}
function phase(k,j){return [ [q(1),q(0)],I,[q(-1),q(0)],[q(0),q(-1)] ][((k*j)%4+4)%4]}
function at(M,j){let v=[Z,Z,Z];for(let {k,v:U} of M.values()){let s=phase(k[0],j);v=v.map((z,i)=>cadd(z,cm(U[i],s)))}return v.map(z=>{if(!z[1].eq(0))throw Error('imag at pair');return z[0]})}
let U=at(u0,1),V=at(u0,0);if(!U[0].eq(1)||!V[0].eq(2)||!U.slice(1).concat(V.slice(1)).every(x=>x.eq(0)))throw Error('pair mismatch');
function ndot(U,V){return U.map((a,i)=>a[0].mul(V[i][0]).add(a[1].mul(V[i][1]))).reduce((a,b)=>a.add(b),q(0))}
let P=q(0),A2=q(0);for(let {k,v} of u0.values()){let kk=norm(k);P=P.add(ndot(v,n0.get(key(k))?.v||zz).mul(kk));A2=A2.add(ndot(v,v).mul(kk*kk));}let H=P.sub(nu.mul(A2));if(!H.eq(q(7781,16000)))throw Error('initial H mismatch');
let sig=q(1,10),delta=q(1,1000000),A00=moment(u0,0,sig),A01=moment(u0,1,sig),A10=moment(a1,0,sig),A11=moment(a1,1,sig),R1=moment(r1,0,sig),R2=moment(r2,0,sig);
// Choose an initial exact rational slab with inherited error zero and verified guards.
let h0=q(1,1000),out;
for(let i=0;i<30;i++){
 let M0=A00.add(A10.mul(h0)),M1=A01.add(A11.mul(h0)),loss=M0.add(delta),sigEnd=sig.sub(loss.mul(h0));
 let residual=R1.mul(pow(h0,2)).div(2).add(R2.mul(pow(h0,3)).div(3)),E=residual.div(q(1).sub(M1.mul(h0)));
 if(sigEnd.n>0n&&M1.mul(h0).le(q(1,2))&&E.le(delta.div(2))){
  let posResidual=A10.add(A01.mul(2)).mul(pow(h0,2)).div(2);
  let eta=delta.mul(h0).add(posResidual).div(q(1).sub(M1.mul(h0)));
  out={h:h0,sigma0:sig,sigmaEnd:sigEnd,M0,M1,delta,R1,R2,residual,E,eta,initialVelocityError:q(0),initialPairError:q(0),A00,A01,A10,A11,H,modeCounts:[u0.size,a1.size,r1.size,r2.size],U:U[0],V:V[0]};break
 }
 h0=h0.div(2);
}
if(!out)throw Error('no cert')

function sqrtCeil(z,scale=1000000000n){if(z.n<0n)throw Error('negative');let N=(z.n*scale*scale+z.d-1n)/z.d;if(N===0n)return q(0);let r=1n<<BigInt(Math.ceil(N.toString(2).length/2));let old;do{old=r;r=(r+N/r)/2n}while(r<old);r=old;if(r*r<N)r++;let y=new Q(r,scale);if(!z.le(y.mul(y)))throw Error('sqrt upper');return y}
function l2square(A,j){let sum=q(0);for(let {k,v} of A.values()){let w=BigInt(norm(k))**BigInt(j);for(let z of v)sum=sum.add(z[0].mul(z[0]).add(z[1].mul(z[1])).mul(w));}return sum}
let RR1=[l2square(r1,0),l2square(r1,1)],RR2=[l2square(r2,0),l2square(r2,1)],L1=RR1.map(z=>sqrtCeil(z)),L2=RR2.map(z=>sqrtCeil(z));
let M10=moment(u0,1),M11=moment(a1,1),M20=moment(u0,2),M21=moment(a1,2),threshold=nu.div(16);
// Use same exact first-order center on every slab, no jumps. Integrate residual polynomial upper.
// Fixed rational microstep, carry actual upper bounds, stop before H1 guard.
let step=q(1,1000000),t=q(0),E0=q(0),X=q(0),slabs=0,rejected=null;
for(let i=0;i<10000;i++){let b=t.add(step),alpha=M10.add(b.mul(M11)),B=M20.add(b.mul(M21));let d2=b.mul(b).sub(t.mul(t)).div(2),d3=b.mul(b).mul(b).sub(t.mul(t).mul(t)).div(3);
 let I0=L1[0].mul(d2).add(L2[0].mul(d3)),I1=L1[1].mul(d2).add(L2[1].mul(d3));
 // exact outward e^x<=1/(1-x), x<1; round upper after each step to avoid enormous fractions
 let Enew=E0.add(I0).div(q(1).sub(alpha.mul(step))),Xnew=X.add(B.mul(step).mul(Enew)).add(I1).div(q(1).sub(alpha.mul(step).mul(2)));
 const ceilTo=(z,scale=1000000000000000n)=>new Q((z.n*scale+z.d-1n)/z.d,scale);
 Enew=ceilTo(Enew);Xnew=ceilTo(Xnew);if(!Xnew.le(threshold.sub(q(1,1000000000)))){rejected={time:b,E0:Enew,X:Xnew};break;}
 E0=Enew;X=Xnew;t=b;slabs++;
}
let H1={RR1,RR2,L1,L2,M10,M11,M20,M21,threshold,step,finalTime:t,slabs,E0,X,rejected};

const pack=x=>x instanceof Q?{exact:x.n.toString()+'/'+x.d.toString(),preview:Number(x.n)/Number(x.d)}:Array.isArray(x)?x.map(pack):typeof x==='object'?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,pack(v)])):x;
console.log(JSON.stringify(pack({analytic:out,H1}),null,2));
