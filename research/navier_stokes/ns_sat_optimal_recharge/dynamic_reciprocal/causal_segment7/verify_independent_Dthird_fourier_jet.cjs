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
function jetAt(e,h){
 let w0=init(e,h);let jets=[w0],n0=nonlinearJet(jets,0,z);
 const U=moment(jets,0,0,z),Z=moment(jets,1,0,z),A=moment(jets,2,0,z),B=moment(jets,3,0,z);
 let P=z,G=z;for(let j of range(3))for(let l of ls){let p=get(w0,j,l).mul(get(n0,j,l)),k=j*j+l*l;P=P.add(p.mul(ii(k)));G=G.add(p.mul(ii(k*k)))}
 let nu=G.div(A).sub(three.mul(P.div(Z))).div(B.div(A).sub(three.mul(A.div(Z))));
 for(let n=0;n<4;n++){let N=nonlinearJet(jets,n,nu),W=new Map;for(let j of range(3+n))for(let l of ls){let v=get(N,j,l).sub(nu.mul(ii(j*j+l*l)).mul(get(jets[n],j,l)));W.set(key(j,l),v)}jets.push(W)}
 let Zj=Array.from({length:5},(_,n)=>moment(jets,1,n,nu)),Aj=Array.from({length:5},(_,n)=>moment(jets,2,n,nu)),Uj=Array.from({length:5},(_,n)=>moment(jets,0,n,nu)),Bj=Array.from({length:5},(_,n)=>moment(jets,3,n,nu));
 function logDer(f,n){let [v,a,b,c,d]=f;switch(n){case 1:return a.div(v);case 2:return b.div(v).sub(a.div(v).pow(2));case 3:return c.div(v).sub(three.mul(a).mul(b).div(v.pow(2))).add(two.mul(a.div(v).pow(3)));case 4:return d.div(v).sub(ii(4).mul(a).mul(c).div(v.pow(2))).sub(three.mul(b.pow(2)).div(v.pow(2))).add(ii(12).mul(a.pow(2)).mul(b).div(v.pow(3))).sub(ii(6).mul(a.div(v).pow(4)));default:throw Error("bad order")}}
 let Ds=Array.from({length:4},(_,n)=>logDer(Aj,n+1).sub(three.mul(logDer(Zj,n+1))));
 return {nu,P,G,U,Z,A,B,Uj,Zj,Aj,Bj,Ds,supports:jets.map(M=>M.size)};
}
let lo=Qq(82555817,67108864),hi=Qq(41277909,33554432),h=ii(1,4);
let r=jetAt(new I(lo,hi),h),rlo=jetAt(new I(lo),h),rhi=jetAt(new I(hi),h);
function floorScaled(q,p){let num=q.n*10n**BigInt(p),a=num/q.d;if(num<0n&&num%q.d!==0n)a--;return a}
function ceilScaled(q,p){return -floorScaled(q.neg(),p)}
function fmt(n,p){let sign=n<0n?"-":"",ss=abs(n).toString().padStart(p+1,"0");return sign+ss.slice(0,-p)+"."+ss.slice(-p)}
function dec(I,p=12){return [fmt(floorScaled(I.a,p),p),fmt(ceilScaled(I.b,p),p)]}
console.log(JSON.stringify({lo:lo.toString(),hi:hi.toString(),supports:r.supports,nu:dec(r.nu),Dprime_lo:dec(rlo.Ds[1],15),Dprime_hi:dec(rhi.Ds[1],15),D:r.Ds.map(x=>dec(x)),Zjets:r.Zj.map(x=>dec(x)),Ajets:r.Aj.map(x=>dec(x))}));
let checks=0;function ck(x){if(!x)throw Error("check "+checks);checks++}
ck(rlo.Ds[0].a.eq(zero)&&rlo.Ds[0].b.eq(zero));ck(rhi.Ds[0].a.eq(zero)&&rhi.Ds[0].b.eq(zero));
ck(rlo.Ds[1].b.lt(zero));ck(zero.lt(rhi.Ds[1].a));
for(let ep of [rlo,rhi]){ck(ep.Uj[1].eq(ep.nu.mul(ep.Z).mul(ii(-2))));ck(ep.Zj[1].eq(ep.P.sub(ep.nu.mul(ep.A)).mul(two)));ck(ep.Aj[1].eq(ep.G.sub(ep.nu.mul(ep.B)).mul(two)))}
let intervals=Array.from({length:4},(_,j)=>jetAt(new I(lo.add(hi.sub(lo).mul(Qq(j,4))),lo.add(hi.sub(lo).mul(Qq(j+1,4)))),h));let hull=n=>new I(min(intervals.map(r=>r.Ds[n].a)),max(intervals.map(r=>r.Ds[n].b)));
let dh2=hull(2),dh3=hull(3);ck(Qq(7496,100000).lt(dh2.a));ck(dh2.b.lt(Qq(7498,100000)));ck(Qq(9515427,100000000).lt(dh3.a));ck(dh3.b.lt(Qq(9517985,100000000)));
for(let box of intervals){ck(zero.lt(box.nu.a));ck(zero.lt(box.Zj[1].a));ck(zero.lt(box.Aj[1].a));}
console.log(JSON.stringify({checks,subdivisions:4,Dsecond:dec(dh2),Dthird:dec(dh3),rootBracket:"D=0 identically by ν calibration; exact opposite signs Dprime at endpoints",scope:"Fourier jets through order four on full periodic 2D3C NS; no spatial truncation of generated modes, no continuum R3 numerical interval claim"}));

