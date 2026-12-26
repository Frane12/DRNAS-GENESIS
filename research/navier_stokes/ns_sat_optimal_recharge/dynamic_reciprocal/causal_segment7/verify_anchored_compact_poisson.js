// Exact rational regression for compact Poisson source split.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(n){return new F(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}lt(b){return this.n*b.d<b.n*this.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1);let checkCount=0;function check(x){if(!x)throw Error('failed check '+checkCount);checkCount++}
const coeff=[1,-4,6,-4,1].map(x=>f(x));
const I=coeff.reduce((s,c,i)=>s.add(c.div(f(3+2*i))),zero),N=one.div(I); // 4πψ(s)=N(1−s²)^4
check(N.mul(I).eq(one));
// 4π (G*ψ)(r)=N[ sum c r^(2+2i)/(3+2i) + sum c(1−r^(2+2i))/(2+2i)] for r≤1.
let pot=Array(11).fill(zero);for(let i=0;i<5;i++){pot[0]=pot[0].add(N.mul(coeff[i]).div(f(2+2*i)));pot[2+2*i]=N.mul(coeff[i]).mul(one.div(f(3+2*i)).sub(one.div(f(2+2*i))))}
function deriv(a){return a.slice(1).map((c,i)=>c.mul(f(i+1)))}
function ev(a,r){return a.reduce((s,c,i)=>s.add(c.mul(r.pow(i))),zero)}
let p=pot,fac=1n;for(let j=0;j<=4;j++){check(ev(p,one).eq(f((j%2?-1n:1n)*fac)));p=deriv(p);fac*=BigInt(j+1)}
// radial Laplacian: p''+2p'/r = sum s(s+1)p_s r^(s−2)
for(let i=0;i<9;i++){let c=pot[i+2].mul(f((i+2)*(i+3)));check(c.eq(i%2?zero:zero.sub(N.mul(coeff[i/2]))))}
let seed=101243n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let dot=(a,b)=>a.reduce((s,x,i)=>s.add(x.mul(b[i])),zero);
for(let i=0;i<512;i++){let k=[f(1+rng(10)),f(rng(20)-10),f(rng(20)-10)],a=[f(rng(21)-10,1+rng(10)),f(rng(21)-10,1+rng(10)),f(rng(21)-10,1+rng(10))],b=[f(rng(21)-10),f(rng(21)-10),f(rng(21)-10)],q=dot(k,a).div(dot(k,k)),u=a.map((x,j)=>x.sub(q.mul(k[j])));check(dot(k,u).eq(zero));check(dot(k,u).mul(dot(k,b)).eq(zero));}
let delta=f(1,4),beta=f(1,10);check(beta.lt(delta));check(beta.lt(f(1,5)));check(f(2).add(f(1,2)).sub(f(5,2)).eq(zero));check(f(2).add(f(1,4)).sub(f(5,2)).eq(f(-1,4)));check(f(1,2).add(delta).eq(f(3,4)));
let ratio=f(9,10);check(f(1,2).lt(ratio.pow(4)));let term=one,sum=zero;for(let j=0;j<512;j++){sum=sum.add(term);check(sum.lt(f(10)));term=term.mul(ratio)}
console.log(checkCount+" exact rational compact-source tests passed");
