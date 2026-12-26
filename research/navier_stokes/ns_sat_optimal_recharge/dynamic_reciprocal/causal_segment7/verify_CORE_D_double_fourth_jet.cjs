const text=console.log;
"use strict";
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d){if(typeof n==="string"&&n.includes("/"))[n,d]=n.split("/");n=BigInt(n);d=BigInt(d??1);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(b.neg())}neg(){return new Q(-this.n,this.d)}mul(b){return new Q(this.n*b.n,this.d*b.d)}div(b){return new Q(this.n*b.d,this.d*b.n)}lt(b){return this.n*b.d<b.n*this.d}toString(){return `${this.n}/${this.d}`}}
let q=(n,d=1)=>new Q(n,d),zero=q(0);function min(xs){return xs.reduce((a,b)=>a.lt(b)?a:b)}function max(xs){return xs.reduce((a,b)=>b.lt(a)?a:b)}
class I{constructor(a,b=a){this.a=a;this.b=b}add(x){return new I(this.a.add(x.a),this.b.add(x.b))}neg(){return new I(this.b.neg(),this.a.neg())}sub(x){return this.add(x.neg())}mul(x){let z=[this.a.mul(x.a),this.a.mul(x.b),this.b.mul(x.a),this.b.mul(x.b)];return new I(min(z),max(z))}div(x){if(!x.b.lt(zero)&&!zero.lt(x.a))throw Error("zero interval");return this.mul(new I(q(1).div(x.b),q(1).div(x.a)))}pow(k){let a=i(1);for(let j=0;j<k;j++)a=a.mul(this);return a}}
let i=(n,d=1)=>new I(q(n,d)),one=i(1),two=i(2),three=i(3),half=i(1,2),z=i(0);
function calc4(e,h){
let U=one.add(e.pow(2).div(i(4))).add(h.pow(2).div(i(4))),Z=one.add(e.pow(2).div(two)).add(i(5,4).mul(h.pow(2))),A=one.add(e.pow(2)).add(i(25,4).mul(h.pow(2))),B=one.add(two.mul(e.pow(2))).add(i(125,4).mul(h.pow(2))),P=e.mul(two.add(three.mul(h))).div(i(8)),GA=e.mul(i(6).add(i(21).mul(h))).div(i(8)),m=A.div(Z),den=B.div(A).sub(three.mul(m)),nu=GA.div(A).sub(three.mul(P.div(Z))).div(den);
let C0=j=>j===0?i(-1):j===1?e.div(two):j===-1?e.neg().div(two):Math.abs(j)===2?h.neg().div(two):z;
let bin=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]],C=[new Map()],N=[];let get=(a,j)=>a.get(j)||z;for(let j=-2;j<=2;j++)C[0].set(j,C0(j));
for(let r=0;r<4;r++){let nm=new Map(),cm=new Map();for(let j=-(3+r);j<=3+r;j++){let v=z;for(let k=0;k<=r;k++)v=v.add(i(bin[r][k]).mul(nu.neg().pow(k)).mul(get(C[r-k],j-1).sub(get(C[r-k],j+1))));v=v.neg().div(two);nm.set(j,v);cm.set(j,v.sub(nu.mul(i(1+j*j)).mul(get(C[r],j))))}N.push(nm);C.push(cm)}
function M(k,r){let out=half.mul(two.mul(nu).neg().pow(r));for(let j=-6;j<=6;j++){let v=z;for(let a=0;a<=r;a++)v=v.add(i(bin[r][a]).mul(get(C[a],j)).mul(get(C[r-a],j)));out=out.add(half.mul(i(1+j*j).pow(k)).mul(v))}return out}
function L4(k){let f=[0,1,2,3,4].map(r=>M(k,r)),a=f[1].div(f[0]),b=f[2].div(f[0]),c=f[3].div(f[0]),d=f[4].div(f[0]);return d.sub(i(4).mul(a).mul(c)).sub(three.mul(b.pow(2))).add(i(12).mul(a.pow(2)).mul(b)).sub(i(6).mul(a.pow(4)))}
return L4(2).sub(three.mul(L4(1)))}
let lo=q(82555817,67108864),hi=q(41277909,33554432);let amin=null,bmax=null;for(let j=0;j<4;j++){let a=lo.add(hi.sub(lo).mul(q(j,4))),b=lo.add(hi.sub(lo).mul(q(j+1,4))),r=calc4(new I(a,b),i(1,4));amin=amin?min([amin,r.a]):r.a;bmax=bmax?max([bmax,r.b]):r.b;}text([Number(amin.n*1000000000n/amin.d)/1e9,Number(bmax.n*1000000000n/bmax.d)/1e9,q(9515427,100000000).lt(amin),bmax.lt(q(9517985,100000000))]);
