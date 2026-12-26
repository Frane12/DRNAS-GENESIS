const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}lt(b){return this.n*b.d<b.n*this.d}abs(){return new F(abs(this.n),this.d)}num(){return Number(this.n)/Number(this.d)}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1);const mn=z=>z.reduce((a,b)=>a.lt(b)?a:b),mx=z=>z.reduce((a,b)=>a.lt(b)?b:a);
class I{constructor(a,b=a){this.a=a;this.b=b}add(x){return new I(this.a.add(x.a),this.b.add(x.b))}sub(x){return new I(this.a.sub(x.b),this.b.sub(x.a))}mul(x){let z=[this.a.mul(x.a),this.a.mul(x.b),this.b.mul(x.a),this.b.mul(x.b)];return new I(mn(z),mx(z))}div(x){if(!x.b.lt(zero)&&!zero.lt(x.a))throw Error('zero interval');return this.mul(new I(one.div(x.b),one.div(x.a)))}sq(){return this.mul(this)}maxabs(){return mx([this.a.abs(),this.b.abs()])}}
const c=(n,d=1)=>new I(f(n,d));const h=x=>x.mul(x).mul(x).div(x.add(c(1))),hp=x=>c(2).mul(x).sub(c(1)).add(c(1).div(x.add(c(1)).sq())),hpp=x=>c(2).sub(c(2).div(x.add(c(1)).sq().mul(x.add(c(1)))));
let U=new I(f(164,100),f(167,100)),V=new I(f(281,100),f(283,100)),A=new I(f(181,100),f(183,100)),B=new I(f(131,100),f(136,100)),q=U.sub(V),dH=h(U).sub(h(V)),dA=A.sub(B),a=hp(U).mul(A).sub(hp(V).mul(B)),k=c(13,4);
let du=k.mul(hpp(U).mul(A).mul(q).add(a).add(hp(U).mul(dA))),dv=k.mul(c(-1).mul(hpp(V).mul(B).mul(q)).sub(a).sub(hp(V).mul(dA))),da=k.mul(hp(U).mul(q).add(dH)),db=k.mul(c(-1).mul(hp(V).mul(q)).sub(dH));
let bounds=[du,dv,da,db].map(x=>x.maxabs()),sum=bounds.reduce((a,b)=>a.add(b),zero);

for(let [x,M] of bounds.map((x,i)=>[x,[17,11,24,33][i]])){if(f(M).lt(x))throw Error('interval bound');}
console.log('4 rational outward bounds passed');
