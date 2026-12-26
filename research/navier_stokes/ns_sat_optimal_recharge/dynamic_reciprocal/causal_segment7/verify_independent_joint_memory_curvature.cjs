// Independent full y=±1 passive scalar Fourier temporal jet intervals, exact rationals.
"use strict";
const abs=n=>n<0n?-n:n;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);this.n=n/g;this.d=d/g}
add(v){return new Q(this.n*v.d+v.n*this.d,this.d*v.d)}
sub(v){return this.add(v.neg())}
neg(){return new Q(-this.n,this.d)}
mul(v){return new Q(this.n*v.n,this.d*v.d)}
div(v){return new Q(this.n*v.d,this.d*v.n)}
lt(v){return this.n*v.d<v.n*this.d}
eq(v){return this.n===v.n&&this.d===v.d}
pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}
toString(){return this.d===1n?`${this.n}`:`${this.n}/${this.d}`}
float(){return Number(this.n)/Number(this.d)}}
const Qq=(n,d=1)=>new Q(n,d),zero=Qq(0),one=Qq(1);
function min(qs){return qs.reduce((a,b)=>a.lt(b)?a:b)}function max(qs){return qs.reduce((a,b)=>a.lt(b)?b:a)}
class I {constructor(a,b=a){if(b.lt(a))throw Error("bad interval");this.a=a;this.b=b}
add(v){return new I(this.a.add(v.a),this.b.add(v.b))}
sub(v){return this.add(v.neg())}
neg(){return new I(this.b.neg(),this.a.neg())}
mul(v){let c=[this.a.mul(v.a),this.a.mul(v.b),this.b.mul(v.a),this.b.mul(v.b)];return new I(min(c),max(c))}
div(v){if(!v.b.lt(zero)&&!zero.lt(v.a))throw Error("interval hits zero");return this.mul(new I(one.div(v.b),one.div(v.a)))}
pow(n){if(n===0)return ii(1);if(n%2===1)return new I(this.a.pow(n),this.b.pow(n));let a=this.a.pow(n),b=this.b.pow(n);return new I(!this.b.lt(zero)&&!zero.lt(this.a)?zero:min([a,b]),max([a,b]))}
eq(v){return this.a.eq(v.a)&&this.b.eq(v.b)}
str(){return [this.a.toString(),this.b.toString()]}
flo(){return [this.a.float(),this.b.float()]}}
const ii=(n,d=1)=>new I(Qq(n,d)),z=ii(0),half=ii(1,2),two=ii(2),three=ii(3);
const binom=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
const range=n=>Array.from({length:2*n+1},(_,i)=>i-n),ls=[-1,1],key=(j,l)=>j+","+l,get=(M,j,l)=>M.get(key(j,l))||z;
function init(e,h){let M=new Map;for(let j of range(2))for(let l of ls){let v=j===0?ii(-l,2):Math.abs(j)===1?e.mul(ii(j,4)):h.mul(ii(-l,4));M.set(key(j,l),v)}return M}
function moment(jets,p,n,nu){
 let s=half.mul(nu.mul(ii(-2)).pow(n)); // exact shear half moment, every spectral weight
 for(let a=0;a<=n;a++)for(let j of range(2+n))for(let l of ls){let w=ii((j*j+l*l)**p).mul(ii(binom[n][a]));s=s.add(w.mul(get(jets[a],j,l)).mul(get(jets[n-a],j,l)))}
 return s;
}
function nonlinearJet(jets,n,nu){let N=new Map;for(let j of range(3+n))for(let l of ls){let s=z;for(let a=0;a<=n;a++){let factor=ii(-l*binom[n][a],2).mul(nu.neg().pow(a));s=s.add(factor.mul(get(jets[n-a],j-1,l).sub(get(jets[n-a],j+1,l))))}N.set(key(j,l),s)}return N}


const nu=ii(7849800,1219392661),jets=[init(ii(1),ii(5,4))],Ns=[];
for(let n=0;n<3;n++){let N=nonlinearJet(jets,n,nu),W=new Map;Ns.push(N);for(let j of range(3+n))for(let l of ls){W.set(key(j,l),get(N,j,l).sub(nu.mul(ii(j*j+l*l)).mul(get(jets[n],j,l))))}jets.push(W)}
const mom=Array.from({length:4},(_,p)=>Array.from({length:4},(_,n)=>moment(jets,p,n,nu)));
const [U,Z,A,B]=mom;
const add=(a,b)=>a.map((v,i)=>v.add(b[i])),sub=(a,b)=>a.map((v,i)=>v.sub(b[i])),scale=(a,b)=>a.map(v=>v.mul(b)),cnt=a=>a.length,constant=v=>[v,z,z],cut=a=>a.slice(0,3);
function prod(a,b){return a.map((v,n)=>{let r=z;for(let i=0;i<=n;i++)r=r.add(a[i].mul(b[n-i]).mul(ii(binom[n][i])));return r})}
function div(a,b){let q=[];for(let n=0;n<a.length;n++){let r=a[n];for(let i=1;i<=n;i++)r=r.sub(ii(binom[n][i]).mul(b[i]).mul(q[n-i]));q.push(r.div(b[0]))}return q}
const c=div(cut(Z),cut(U)),m=div(cut(A),cut(Z)),b=div(cut(B),cut(A)),gm=div(c,m),delta=sub(m,c),V=sub(b,m),J=add(prod(cut(A),V),prod(cut(Z),prod(delta,delta))),j=div(J,cut(A)),k=sub(j,c);
const mu=div(Z.slice(1,4),cut(Z)),a=div(A.slice(1,4),cut(A)),Dq=sub(a,scale(mu,ii(5,3)));
function source(p){return Array.from({length:3},(_,n)=>{let r=z;for(let i=0;i<=n;i++)for(let j of range(3+n))for(let l of ls)r=r.add(get(Ns[i],j,l).mul(get(jets[n-i],j,l)).mul(ii(binom[n][i]*(j*j+l*l)**p)));return r})}
const P=source(1),GA=source(2),n=sub(div(GA,cut(A)),scale(prod(c,sub(constant(three),gm)),nu)),FJ=sub(scale(n,two),scale(mu,ii(5,3)));
let checks=0;function ck(a,b,msg){checks++;if(!a.eq(b))throw Error(msg+": "+a.str()+" vs "+b.str())}
for(let t=0;t<3;t++){ck(U[t+1],nu.mul(ii(-2)).mul(Z[t]),"energy "+t);ck(Z[t+1],two.mul(P[t].sub(nu.mul(A[t]))),"Z law "+t);ck(A[t+1],two.mul(GA[t].sub(nu.mul(B[t]))),"A law "+t)}
let js=[z,z,z];
function accumulate(vec,lambda,factor){
 let Lc=sub(constant(ii(lambda)),c),Y=prod(Lc,vec); // sqrt(lambda) cancels in inner products
 for(let n=0;n<3;n++)for(let i=0;i<=n;i++)js[n]=js[n].add(ii(binom[n][i]*lambda).mul(factor).mul(Y[i]).mul(Y[n-i]));
}
accumulate([ii(1),nu.neg(),nu.pow(2)],1,half);
for(let j of range(4))for(let l of ls)accumulate(jets.slice(0,3).map(v=>get(v,j,l)),j*j+l*l,ii(1));
for(let t=0;t<3;t++){ck(J[t],js[t],"J direct spectral Y² "+t);ck(J[t],sub(sub(cut(B),scale(prod(c,cut(A)),two)),scale(prod(prod(c,c),cut(Z)),ii(-1)))[t],"J expanded "+t)}
function clockF(f){
 return [f[0].div(Z[0]),
 f[1].sub(mu[0].mul(f[0])).div(Z[0].pow(2)),
 f[2].sub(three.mul(mu[0]).mul(f[1])).add(two.mul(mu[0].pow(2)).sub(mu[1]).mul(f[0])).div(Z[0].pow(3))];
}
const W=clockF(Dq),K=scale(clockF(k),two.mul(nu)),WJ=clockF(FJ);
for(let i=0;i<3;i++)ck(W[i].add(K[i]),WJ[i],"WJ cancellation "+i);
const KssJ=two.mul(nu).mul(J[2].sub(two.mul(a[0]).add(three.mul(mu[0])).mul(J[1])).add(a[0].add(two.mul(mu[0])).mul(a[0].add(mu[0])).sub(a[1].add(mu[1])).mul(J[0]))).div(A[0].mul(Z[0].pow(3))).sub(ii(16).mul(nu.pow(3)).div(U[0].pow(3)));
ck(KssJ,K[2],"Kss joint reconstruction");
const Kdirect=scale(sub(div(J,prod(cut(A),cut(Z))),div(constant(ii(1)),cut(U))),two.mul(nu));
const Kdirect1=Kdirect[1].div(Z[0]),Kdirect2=Kdirect[2].sub(mu[0].mul(Kdirect[1])).div(Z[0].pow(2));
ck(Kdirect[0],K[0],"K direct value");ck(Kdirect1,K[1],"K direct slope");ck(Kdirect2,K[2],"K direct curvature");
const out={checks,...Object.fromEntries(Object.entries({U,Z,A,B,J,c,m,V,delta,P,GA,n,k,mu,a,W,K,WJ}).map(([name,v])=>[name,v.map(x=>({exact:x.str()[0],preview:x.flo()[0]}))]))};
globalThis.out=out; console.log(JSON.stringify(out,null,2));
