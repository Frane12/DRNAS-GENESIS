// Exact rational audit of both alternative signed axial decompositions.
// node axis_joint_weight_exact.js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denominator');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new F(-this.n,this.d)}sub(b){return this.add(b.neg())}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),k=f(13,4),sum=(a)=>a.reduce((s,x)=>s.add(x),zero);
let state=1234567;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}


let checks=0;function eq(a,b){if(a.sub(b).n!==0n)throw Error('identity failed');checks++}

const avg=x=>sum(x).div(f(x.length)),map=(x,y,F)=>x.map((v,i)=>F(v,y[i])),prod=(x,y)=>map(x,y,(a,b)=>a.mul(b)),cov=(x,y)=>avg(prod(x,y)).sub(avg(x).mul(avg(y)));
for(let c=0;c<512;c++){
 let n=3+rnd(5),arr=()=>Array.from({length:n},()=>f(rnd(40)-20,1+rnd(10))),s=arr(),h=arr(),k0=arr(),dK=arr(),ls=arr(),lh=arr(),dk=arr(),nu=f(1+rnd(5),1+rnd(15));
 let s2=s.map(x=>x.pow(2)),h2=h.map(x=>x.pow(2)),m=avg(s),b=m.neg(),V=avg(s2).sub(m.pow(2)),H2=avg(h2),Q=V.mul(half).add(H2.div(f(6))),K11=s.map((x,i)=>k0[i].sub(x.pow(2).mul(half)).sub(h2[i].div(f(6))));
 let Ds=s.map((x,i)=>x.pow(2).neg().sub(K11[i]).add(nu.mul(ls[i]))),Dh=h.map((x,i)=>s[i].mul(x).sub(dK[i]).add(nu.mul(lh[i])));
 let mprime=avg(Ds).add(cov(s,s)),Vprime=two.mul(avg(prod(s,Ds))).add(cov(s,s2)).sub(two.mul(m).mul(mprime));
 let Hprime=two.mul(avg(prod(h,Dh))).add(cov(s,h2)),Qprime=Vprime.mul(half).add(Hprime.div(f(6)));
 let rest=b.mul(V).sub(b.mul(H2).div(three)).add(f(2,3).mul(cov(s,h2))).sub(avg(prod(h,dK)).div(three)).add(nu.mul(cov(s,ls))).add(nu.div(three).mul(avg(prod(h,lh))));
 let aprime=avg(dk).add(cov(s,k0)),Xprime=aprime.sub(Qprime);
 eq(Qprime,rest.sub(cov(s,k0)));
 eq(Xprime,avg(dk).add(two.mul(cov(s,k0))).sub(rest));
 eq(aprime.add(Qprime),avg(dk).add(rest));
}
console.log(JSON.stringify({cases:512,exact_assertions:checks,all_pass:true}));