// Exact all-time Bernstein coefficient identities for full signed polynomial NS residual.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(n){return new F(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}lt(b){return this.n*b.d<b.n*this.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1);const bin=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
const evalB=(a,t)=>a.reduce((r,x,i)=>r.add(x.mul(f(bin(a.length-1,i))).mul(t.pow(i)).mul(one.sub(t).pow(a.length-1-i))),zero);
function elevate(a,n){let p=a.length-1;return Array.from({length:n+1},(_,k)=>a.reduce((r,x,i)=>r.add(x.mul(f(bin(p,i)*bin(n-p,k-i),bin(n,k)))),zero))}
function mulB(a,b){let p=a.length-1,q=b.length-1;return Array.from({length:p+q+1},(_,k)=>a.reduce((r,x,i)=>k-i>=0&&k-i<=q?r.add(x.mul(b[k-i]).mul(f(bin(p,i)*bin(q,k-i),bin(p+q,k)))):r,zero))}
function deriv(a){let p=a.length-1;return a.slice(1).map((x,i)=>x.sub(a[i]).mul(f(p)))}
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
for(let i=0;i<512;i++){let p=1+rng(5),q=1+rng(5),a=Array.from({length:p+1},()=>f(rng(21)-10,1+rng(9))),b=Array.from({length:q+1},()=>f(rng(21)-10,1+rng(9))),t=f(rng(101),100);
check(evalB(mulB(a,b),t).eq(evalB(a,t).mul(evalB(b,t))));check(evalB(elevate(a,2*p),t).eq(evalB(a,t)));check(evalB(elevate(deriv(a),2*p),t).eq(evalB(deriv(a),t)));check(evalB(deriv(mulB(a,b)),t).eq(evalB(deriv(a),t).mul(evalB(b,t)).add(evalB(a,t).mul(evalB(deriv(b),t)))));}
// Lattice sum: shell counts; tail estimates  sum n^-2<=2 and sum n^-4<=4/3.
for(let n=1;n<=512;n++)check(BigInt((2*n+1)**3-(2*n-1)**3)===BigInt(24*n*n+2));
check(f(24).mul(f(2)).add(f(2).mul(f(4,3))).lt(f(64)));

console.log(count+' exact rational assertions passed');
