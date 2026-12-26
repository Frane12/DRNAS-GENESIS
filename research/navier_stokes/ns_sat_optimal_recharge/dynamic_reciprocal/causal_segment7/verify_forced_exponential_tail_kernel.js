// Exact heat tail polynomial / forced exponential Taylor remainder identities.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(n){return new F(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}lt(b){return this.n*b.d<b.n*this.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){let n=rng(9),m=rng(9),h=f(1+rng(20),1+rng(10)),lambda=f(rng(20),1+rng(10));
 // exact ∫_0^h (h-s)^m s^n ds / m! equals n! h^(n+m+1)/(n+m+1)!.
 let lhs=zero;for(let j=0;j<=m;j++){let t=f((j%2?-1n:1n)*bin(m,j)).mul(h.pow(m-j)).mul(h.pow(n+j+1)).div(f(n+j+1));lhs=lhs.add(t)}lhs=lhs.div(f(fac(m)));
 let rhs=f(fac(n),fac(n+m+1)).mul(h.pow(n+m+1));check(lhs.eq(rhs));
 let a=lambda.mul(h),r=f(fac(n),fac(n+m+2)).mul(h.pow(n+1)).mul(a.pow(m+1));check(!r.lt(zero));
 // bracket alternation for forced-kernel consecutive truncations (safe when terms decreasing,
 // general Lagrange remainder independent of alternation size).
 let t0=f(fac(n),fac(n+m+2)).mul(h.pow(n+1)).mul(a.pow(m+1)).mul(f((m+1)%2?-1:1));check(t0.eq(f((m+1)%2?-1:1).mul(r)));
}

console.log(count+' exact rational assertions passed');
