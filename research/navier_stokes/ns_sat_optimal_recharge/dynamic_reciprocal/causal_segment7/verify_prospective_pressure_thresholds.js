// Exact rational test of common-relative pressure split and Theta threshold identities.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),kap=f(13,4);
const h=x=>x.mul(x).mul(x).div(x.add(one)),hp=x=>x.mul(x).mul(two.mul(x).add(three)).div(x.add(one).mul(x.add(one)));
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){
 let U=f(1+rng(20),1+rng(10)),V=U.add(f(1+rng(20),1+rng(10))),rho=f(1+rng(20),1+rng(10)),A=f(rng(21)-10,1+rng(10)),B=f(rng(21)-10,1+rng(10)),q=U.sub(V),dH=h(U).sub(h(V)),dA=A.sub(B),mean=A.add(B).div(two),b=zero.sub(q).div(rho);
 let Bp=kap.mul(hp(U).mul(A).sub(hp(V).mul(B)).mul(q).add(dH.mul(dA)));
 let common=kap.mul(q).mul(hp(U).sub(hp(V))).mul(mean),relative=kap.mul(dH.add(q.mul(hp(U).add(hp(V))).div(two))).mul(dA);
 check(Bp.eq(common.add(relative)));
 let Theta=dA.div(rho.mul(b.mul(b))),Db=b.mul(b).sub(dA.div(rho)),rhop=q,K=rho.mul(b.mul(b)).div(two);
 check(Db.eq(b.mul(b).mul(one.sub(Theta))));
 let Kp=rhop.mul(b.mul(b)).div(two).add(rho.mul(b).mul(Db));
 check(Kp.eq(rho.mul(b).mul(b).mul(b).mul(half.sub(Theta))));
 let Ce=dH.div(q),W=two.mul(kap).mul(Ce).div(rho.mul(rho)),S=kap.mul(dH).mul(q).div(rho.mul(rho).mul(rho));
 check(S.eq(W.mul(K)));
 let Sp=Bp.div(rho.mul(rho).mul(rho)).add(three.mul(b).mul(S));
 let CPrime=hp(U).mul(A).sub(hp(V).mul(B)).sub(Ce.mul(dA)).div(q);
 let Wp=two.mul(kap).mul(CPrime.add(two.mul(b).mul(Ce))).div(rho.mul(rho));
 check(Sp.eq(Wp.mul(K).add(W.mul(Kp))));
}

console.log(count+' exact rational assertions passed');
