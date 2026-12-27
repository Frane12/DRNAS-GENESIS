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

const e=ii(1),h=ii(5,4),nu=ii(7849800,1219392661);
function compute(nu,e,h){
let jets=[init(e,h)],N0=nonlinearJet(jets,0,nu);
for(let n=0;n<2;n++){let N=nonlinearJet(jets,n,nu),W=new Map;for(let j of range(3+n))for(let l of ls){let v=get(N,j,l).sub(nu.mul(ii(j*j+l*l)).mul(get(jets[n],j,l)));W.set(key(j,l),v)}jets.push(W)}
let [[U,Up,Upp],[Z,Zp,Zpp],[A,Ap,App],[B,Bp,Bpp]]=Array.from({length:4},(_,p)=>Array.from({length:3},(_,n)=>moment(jets,p,n,nu)));
let P=Zp.div(two).add(nu.mul(A)),GA=Ap.div(two).add(nu.mul(B)),Pp=Zpp.div(two).add(nu.mul(Ap)),GAp=App.div(two).add(nu.mul(Bp)),a=Ap.div(A),mu=Zp.div(Z),c=Z.div(U),m=A.div(Z),b=B.div(A),gm=c.div(m),delta=ii(1).sub(gm),V=b.sub(m),Dlt=m.sub(c),j=b.sub(two.mul(c)).add(c.mul(gm)),g=GA.div(A),p=P.div(Z),n=g.sub(nu.mul(c).mul(three.sub(gm))),W=a.sub(ii(5,3).mul(mu)).div(Z),WJ=W.add(two.mul(nu).mul(j.sub(c)).div(Z)),WJ2=two.mul(n).sub(ii(5,3).mul(mu)).div(Z);
let mup=Zpp.div(Z).sub(mu.pow(2)),ap=App.div(A).sub(a.pow(2)),cp=c.mul(mu.add(two.mul(nu).mul(c))),mp=m.mul(a.sub(mu)),bp=Bp.div(A).sub(b.mul(a)),gmp=gm.mul(two.mul(mu).add(two.mul(nu).mul(c)).sub(a)),jp=bp.sub(two.sub(gm).mul(cp)).add(c.mul(gmp)),np=GAp.div(A).sub(g.mul(a)).sub(nu.mul(three.sub(gm).mul(cp).sub(c.mul(gmp)))),Ws=ap.sub(ii(5,3).mul(mup)).sub(mu.mul(a.sub(ii(5,3).mul(mu)))).div(Z.pow(2)),WJs=Ws.add(two.mul(nu).mul(jp.sub(cp).sub(mu.mul(j.sub(c)))).div(Z.pow(2))),WJs2=two.mul(np).div(Z.pow(2)).sub(ii(10,3).mul(Pp.sub(nu.mul(Ap))).div(Z.pow(3))).sub(mu.mul(WJ).div(Z)).add(ii(5,3).mul(mu.div(Z).pow(2)));
let AVp=Bp.sub(two.mul(A).mul(Ap).div(Z)).add(A.pow(2).mul(Zp).div(Z.pow(2))),ZDlt2p=Zp.mul(Dlt.pow(2)).add(two.mul(Z).mul(Dlt).mul(mp.sub(cp))),ell=U.mul(B).sub(Z.mul(A)).div(U.mul(A).sub(Z.pow(2))),So=GA.sub(ell.mul(P));
return {U,Z,A,B,P,GA,Pp,GAp,Bp,Zp,Ap,AVp,ZDlt2p,ell,So,W,Ws,WJ,WJ2,WJs,WJs2,n,j,net:n.sub(nu.mul(j)),mu,m,c,gm,V,Dlt,Up,Upp,Zpp,App,nu};
}
const x=compute(nu,e,h),x0=compute(ii(0),e,h),x1=compute(ii(1),e,h);
const dWJnu=x1.WJ.sub(x0.WJ);
const expectedWJs=ii(699352433777487020195676160n,12085342169029860464822703693n),expectedSlope=ii(156082260608n,405469434825n);
if(!x.WJ.eq(z)||!x.WJ2.eq(z)||!x.WJs.eq(expectedWJs)||!x.WJs2.eq(expectedWJs)||!dWJnu.eq(expectedSlope))throw Error("exact mismatch");
for (const k of ["W","Ws","Zp","Ap","AVp","ZDlt2p","n","net","WJs"]) if(!zero.lt(x[k].a)) throw Error("nonpositive "+k);
if(!x.So.b.lt(zero))throw Error("So nonnegative");
if(!dWJnu.eq(ii(10,3).mul(x.m).sub(two.mul(x.c).mul(three.sub(x.gm))).div(x.Z)))throw Error("wrong affine slope");
if(!x.Up.eq(ii(-2).mul(nu).mul(x.Z))||!x.Upp.eq(ii(-2).mul(nu).mul(x.Zp)))throw Error("energy mismatch");
let out=Object.fromEntries(Object.entries({...x,dWJnu}).map(([k,v])=>[k,{exact:v.str()[0],float:v.flo()[0]}]));
globalThis.out=out; console.log(JSON.stringify(out,null,2));
