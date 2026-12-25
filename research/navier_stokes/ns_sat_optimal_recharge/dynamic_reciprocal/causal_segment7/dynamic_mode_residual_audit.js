// Exact Duhamel residual correction and conjugate-pair forcing selection algebra.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(n){return new F(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}lt(b){return this.n*b.d<b.n*this.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1);
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){let v=f(rng(21)-10,1+rng(10)),h=f(rng(21)-10,1+rng(10)),vt=f(rng(21)-10,1+rng(10)),l=f(1+rng(10),1+rng(10)),b=f(rng(21)-10,1+rng(10)); // symbolic scalar bilinear N(a,b)=b0*a*b, modal projection placeholder
 let N=(x,y)=>b.mul(x).mul(y),r=vt.add(l.mul(v)).add(N(v,v)),sel=rng(2),rhoT=f(sel).mul(r).mul(f(-1)).sub(l.mul(h)),direct=vt.add(rhoT).add(l.mul(v.add(h))).add(N(v.add(h),v.add(h))),expected=r.mul(f(1-sel)).add(N(v,h)).add(N(h,v)).add(N(h,h));check(direct.eq(expected));
 // exact integrated polynomial residual energy Gram
 let p=[f(rng(21)-10,1+rng(10)),f(rng(21)-10,1+rng(10)),f(rng(21)-10,1+rng(10))],t=f(1+rng(9),1+rng(10)),a=zero;for(let j=0;j<3;j++)for(let m=0;m<3;m++)a=a.add(p[j].mul(p[m]).mul(t.pow(j+m+1)).div(f(j+m+1)));check(!a.lt(zero));
 // rank equivalence for additive known diagonal quadratic objective, not future nonlinear optimum
 let weights=Array.from({length:6},()=>f(rng(100),1+rng(9)));let sorted=weights.slice().sort((x,y)=>x.lt(y)?1:y.lt(x)?-1:0),best=sorted.slice(0,3).reduce((s,x)=>s.add(x),zero);for(let n=0;n<6;n++)for(let j=n+1;j<6;j++)for(let k=j+1;k<6;k++)check(!best.lt(weights[n].add(weights[j]).add(weights[k])));
}

console.log(JSON.stringify({exact_checks:count}));
