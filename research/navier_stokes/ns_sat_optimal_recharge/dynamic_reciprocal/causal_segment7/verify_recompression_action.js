// Exact rational algebra: no floating-point tolerance.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}ge(b){return this.n*b.d>=b.n*this.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),two=f(2),four=f(4);
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){
 let a=f(1+rng(20),1+rng(10)),b=f(1+rng(20),1+rng(10)),c=a.mul(b).mul(f(rng(21)-10,10)),w=a.add(b).div(two),d2=a.mul(a).add(b.mul(b)).sub(two.mul(c));
 let J=a.mul(a).mul(a).add(b.mul(b).mul(b)).sub(a.add(b).mul(c));
 check(J.eq(w.mul(d2.add(a.sub(b).mul(a.sub(b))))));check(J.ge(w.mul(d2))); // Exact stock decomposition includes both radial and angular motion.
 // Rational (rho=square) and arbitrary axial velocity q; proof allows any pair direction.
 let r=f(1+rng(20),1+rng(10)),rho=r.mul(r),q=f(rng(21)-10,1+rng(10));
 let v=zero.sub(q).div(two.mul(rho).mul(r));check(four.mul(w).mul(v.mul(v)).eq(w.mul(q.mul(q)).div(rho.mul(rho).mul(rho))));
 let transverse=f(rng(21),1+rng(10)); let angSpeed2=transverse.mul(transverse).div(rho.mul(rho)); let A=four.mul(v.mul(v)).add(angSpeed2.div(rho)); check(A.eq(q.mul(q).add(transverse.mul(transverse)).div(rho.mul(rho).mul(rho))));
 // h(s)=s^3/(s+cap), actual divided difference, exact high-speed comparability.
 let U=f(1+rng(20),1+rng(10)),V=U.add(f(1+rng(20),1+rng(10))),cap=f(1+rng(10),1+rng(10)),hh=x=>x.mul(x).mul(x).div(x.add(cap));let Ce0=hh(V).sub(hh(U)).div(V.sub(U));let formula=U.add(V).sub(cap).add(cap.mul(cap).mul(cap).div(U.add(cap).mul(V.add(cap))));check(Ce0.eq(formula));check(U.add(V).ge(Ce0));if(U.add(V).ge(two.mul(cap)))check(Ce0.ge(U.add(V).div(two)));
 // Exact discrete weighted Cauchy and allocation for arbitrary disjoint time segments.
 let ts=zero,vs=zero,action=zero;for(let j=0;j<5;j++){let t=f(1+rng(20),1+rng(10)),z=f(rng(20),1+rng(10));ts=ts.add(t);vs=vs.add(t.mul(z));action=action.add(t.mul(z.mul(z)))}
 check(ts.mul(action).ge(vs.mul(vs)));
 // Exact axial delay decomposition for arbitrary positive rho,b,Ce and signed Xi,v,Ce'.
 let B=f(1+rng(9),1+rng(9)),Ce=f(1+rng(9),1+rng(9)),X=f(rng(21)-10,1+rng(9)),nu=f(rng(21)-10,1+rng(9)),Cp=f(rng(21)-10,1+rng(9)),k=f(13,4);
 let K=rho.mul(B.mul(B)).div(two),W=two.mul(k).mul(Ce).div(rho.mul(rho)),S=K.mul(W);
 let Kp=rho.mul(B).mul(X.sub(nu)),Wp=two.mul(k).mul(Cp.add(two.mul(B).mul(Ce))).div(rho.mul(rho));
 let rate=Kp.mul(W).add(K.mul(Wp));
 check(rate.eq(two.mul(B).mul(S).add(k.mul(B.mul(B)).mul(Cp).div(rho)).add(two.mul(k).mul(Ce).mul(B).mul(X.sub(nu)).div(rho))));
}

console.log(count+' exact rational checks passed');
