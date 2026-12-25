function audit(ABC,HEL){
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
function initial(){let o=new Map(),abc=ABC,h=HEL;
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
let U=at(u0,1),V=at(u0,0);if(!U.slice(1).concat(V.slice(1)).every(x=>x.eq(0)))throw Error('pair mismatch');
function ndot(U,V){return U.map((a,i)=>a[0].mul(V[i][0]).add(a[1].mul(V[i][1]))).reduce((a,b)=>a.add(b),q(0))}
let P=q(0),A2=q(0);for(let {k,v} of u0.values()){let kk=norm(k);P=P.add(ndot(v,n0.get(key(k))?.v||zz).mul(kk));A2=A2.add(ndot(v,v).mul(kk*kk));}let H=P.sub(nu.mul(A2));

function pfrom(N){let R=new Map();for(let {k,v} of N.values()){let kk=norm(k);if(!kk)continue;let p=cs(cm(cs(I,-1),dot(k,v)),q(1,kk));if(!cz(p))R.set(key(k),{k,v:p})}return R}
function mapscale(A,c){let M=new Map();for(let {k,v} of A.values())addmode(M,k,v.map(z=>cs(z,c)));return M}
function rawder(A,B){return plus(raw(A,B),raw(B,A))}
let N0=raw(u0,u0),N1=rawder(a1,u0),a2=plus(proj(N1),diff(a1,nu)),N2=plus(rawder(a2,u0),mapscale(raw(a1,a1),2)),p0=pfrom(N0),p1=pfrom(N1),p2=pfrom(N2);
function phase(k,j){return [[q(1),q(0)],I,[q(-1),q(0)],[q(0),q(-1)]][((k*j)%4+4)%4]}
function atp(P,j,d){let out=Z;for(let {k,v} of P.values()){let m=phase(k[0],j);for(let z=0;z<d;z++)m=cm(m,cs(I,k[0]));out=cadd(out,cm(v,m))}if(!out[1].eq(0))throw Error("imag p");return out[0]}
function atu(A,j,lap,der){let out=Z;for(let {k,v} of A.values()){let m=cs(phase(k[0],j),BigInt(-norm(k))**BigInt(lap));for(let z=0;z<der;z++)m=cm(m,cs(I,k[0]));out=cadd(out,cm(v[0],m))}if(!out[1].eq(0))throw Error("imag u");return out[0]}
function endpoint(j){let U=atu(u0,j,0,0),ap=atp(p0,j,1).neg(),acc=ap.add(nu.mul(atu(u0,j,1,0))),ap1=atp(p1,j,1).add(atp(p0,j,2).mul(U)).neg(),ap2=atp(p2,j,1).add(atp(p1,j,2).mul(U).mul(2)).add(atp(p0,j,3).mul(U).mul(U)).add(atp(p0,j,2).mul(acc)).neg(),acc1=ap1.add(nu.mul(atu(a1,j,1,0).add(U.mul(atu(u0,j,1,1)))));return {U,acc,acc1,ap,ap1,ap2}}

let Z0=q(0),A20=q(0),Zp=q(0),Ap=q(0),Zpp=q(0),App=q(0);
for(let {k,v} of u0.values()){let kk=norm(k);Z0=Z0.add(ndot(v,v).mul(kk));A20=A20.add(ndot(v,v).mul(kk*kk));Zp=Zp.add(ndot(v,a1.get(key(k))?.v||zz).mul(2*kk));Ap=Ap.add(ndot(v,a1.get(key(k))?.v||zz).mul(2*kk*kk));Zpp=Zpp.add(ndot(v,a2.get(key(k))?.v||zz).mul(2*kk));App=App.add(ndot(v,a2.get(key(k))?.v||zz).mul(2*kk*kk))}
for(let {k,v} of a1.values()){let kk=norm(k);Zpp=Zpp.add(ndot(v,v).mul(2*kk));App=App.add(ndot(v,v).mul(2*kk*kk))}
if(!Zp.eq(H.mul(2)))throw Error('Zp');
let chi2=q(1).div(A20).add(q(1).div(Z0.mul(Z0).mul(Z0))),lz=Zp.div(Z0),la=Ap.div(A20),lg=lz.mul(3).sub(la),chi2p=lg.div(A20),chi2pp=lg.mul(lg).add(Zpp.div(Z0).sub(lz.mul(lz)).mul(3)).sub(App.div(A20).sub(la.mul(la))).div(A20);
let X=endpoint(1),Y=endpoint(0),d=X.U.sub(Y.U),hfn=v=>v.mul(v).mul(v).div(v.add(1)),hpfn=v=>v.mul(2).sub(1).add(q(1).div(v.add(1).mul(v.add(1))));
let bp=hpfn(X.U).mul(X.ap).sub(hpfn(Y.U).mul(Y.ap)).mul(d).add(hfn(X.U).sub(hfn(Y.U)).mul(X.ap.sub(Y.ap))).mul(q(13,4)),bpf=X.U.mul(X.ap).sub(Y.U.mul(Y.ap)).mul(2).mul(d).add(X.U.mul(X.U).sub(Y.U.mul(Y.U)).mul(X.ap.sub(Y.ap))).mul(q(13,4));
let out={ABC,HEL,Z0,A20,P,H,Zp,Ap,Zpp,App,chi2,chi2p,chi2pp,bp,bpf,lz,la};
let pack=x=>x instanceof Q?{exact:x.n.toString()+'/'+x.d.toString(),preview:Number(x.n)/Number(x.d)}:Array.isArray(x)?x.map(pack):typeof x==='object'?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,pack(v)])):x;return pack(out);

}
const cases=[[[0,-2,2,0],3],[[1,-2,2,0],4],[[1,-2,2,1],3],[[1,-1,2,0],3],[[2,-2,2,1],4],[[2,-2,2,2],3],[[2,-1,2,0],4],[[2,-1,2,1],3],[[2,0,0,-2],3],[[2,0,1,-2],4],[[2,0,1,-1],3],[[2,0,2,-1],4],[[2,0,2,0],3],[[2,1,1,-2],3],[[2,1,2,-2],4],[[2,1,2,-1],3],[[2,2,2,-2],3],[[0,0,-1,1],-3],[[2,1,1,-3],2],[[2,-3,0,3],1],[[-1,-3,3,1],3],[[1,2,-3,-1],-4],[[1,-3,3,1],4],[[3,1,3,-1],1],[[-3,0,1,0],-3],[[3,2,3,0],1]];
console.log(JSON.stringify(cases.map(([abc,h])=>audit(abc,h)),null,2));
