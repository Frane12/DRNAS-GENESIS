// Full uniform traceless pressure multiplier and finite-shell scaling regression.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(n){return new F(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),dot=(a,b)=>a.reduce((s,x,i)=>s.add(x.mul(b[i])),zero),vs=(a,s)=>a.map(x=>x.mul(s)),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),eq=(a,b)=>a.every((x,i)=>x.eq(b[i]));
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){
 let k=[f(1+rng(9)),f(rng(19)-9),f(rng(19)-9)],a=[f(rng(21)-10),f(rng(21)-10),f(rng(21)-10)],u=sub(a,vs(k,dot(k,a).div(dot(k,k)))),g=vs(k,f(rng(21)-10,1+rng(9)));
 const T=x=>sub(vs(k,dot(k,x).div(dot(k,k))),vs(x,f(1,3))); // M∞/(4π)
 check(dot(k,u).eq(zero));check(eq(T(u),vs(u,f(-1,3))));check(eq(T(g),vs(g,f(2,3))));
 // local homogeneous derivative identity using rational Pythagorean velocity
 let c=f(1+rng(9),1+rng(9)),v=[f(3).mul(c),f(4).mul(c),zero],r=f(5).mul(c),h=vs(v,r),Dh=x=>x.map((z,j)=>r.mul(z).add(v[j].mul(dot(v,x)).div(r)));check(eq(Dh(v),vs(h,two)));
 // full pressure pairing vanishes since spectral action on u,g fixed eigvalues
 let p=[f(rng(21)-10),f(rng(21)-10),f(rng(21)-10)];
 check(dot(Dh(p),vs(v,f(-1,3))).add(dot(h,vs(p,f(2,3)))).eq(zero));
}
for(let N=0;N<128;N++)for(let m of [1,2,3,4,5,7]){let z=f(2n**BigInt(m));let direct=zero;for(let i=0;i<=N;i++)direct=direct.add(z.pow(i));let rhs=z.pow(N+1).sub(one).div(z.sub(one));check(direct.eq(rhs));}

console.log(count+' exact rational checks passed');
