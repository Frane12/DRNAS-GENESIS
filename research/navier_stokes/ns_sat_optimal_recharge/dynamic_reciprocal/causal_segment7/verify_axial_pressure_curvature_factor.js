// Exact signed raw pressure event factorization, up through second jets.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),four=f(4),six=f(6);
class J{constructor(v,p=zero,pp=zero){this.v=v;this.p=p;this.pp=pp}add(b){return new J(this.v.add(b.v),this.p.add(b.p),this.pp.add(b.pp))}sub(b){return new J(this.v.sub(b.v),this.p.sub(b.p),this.pp.sub(b.pp))}mul(b){return new J(this.v.mul(b.v),this.p.mul(b.v).add(this.v.mul(b.p)),this.pp.mul(b.v).add(two.mul(this.p).mul(b.p)).add(this.v.mul(b.pp)))}inv(){let v2=this.v.mul(this.v),v3=v2.mul(this.v);return new J(one.div(this.v),zero.sub(this.p).div(v2),two.mul(this.p.mul(this.p)).div(v3).sub(this.pp.div(v2)))}div(b){return this.mul(b.inv())}sq(){return this.mul(this)}}
const c=x=>new J(f(x)),k=new J(f(13,4)),h=x=>x.mul(x).mul(x).div(x.add(c(1))),hp=x=>x.mul(x).mul(c(2).mul(x).add(c(3))).div(x.add(c(1)).sq());
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
function rand(){return f(rng(21)-10,1+rng(10))}
for(let i=0;i<512;i++){
 let u=f(1+rng(20),1+rng(10)),v=u.add(f(1+rng(20),1+rng(10))),U=new J(u,rand(),rand()),V=new J(v,rand(),rand()),A=new J(rand(),rand(),rand()),B=new J(rand(),rand(),rand()),q=U.sub(V),M=U.add(V),g=V.sub(U),D=U.add(c(1)).mul(V.add(c(1)));
 let direct=k.mul(q.mul(hp(U).mul(A).sub(hp(V).mul(B))).add(h(U).sub(h(V)).mul(A.sub(B))));
 let C=c(4).mul(M.sub(c(1))).mul(D.sq()).add(M.add(c(2)).sq()),N=c(2).mul(g).mul(c(2).mul(D.sq()).sub(M).sub(c(2))),P=k.mul(q).div(c(2).mul(D.sq())),F0=C.mul(A.sub(B)).sub(N.mul(A.add(B).div(c(2)))),split=P.mul(F0);
 check(direct.v.eq(split.v));check(direct.p.eq(split.p));check(direct.pp.eq(split.pp));check(direct.pp.eq(P.pp.mul(F0.v).add(two.mul(P.p).mul(F0.p)).add(P.v.mul(F0.pp))));
 // Explicit 6 surviving scalar terms of the 12 full tensor product expansion.
 let a0=hp(U).mul(A).sub(hp(V).mul(B)),e=h(U).sub(h(V)),dA=A.sub(B);
 let sum=k.v.mul(a0.pp.mul(q.v).add(two.mul(a0.p).mul(q.p)).add(a0.v.mul(q.pp)).add(e.pp.mul(dA.v)).add(two.mul(e.p).mul(dA.p)).add(e.v.mul(dA.pp)));
 check(sum.eq(direct.pp));
}

console.log(count+' exact rational assertions passed');
