
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);
const q=(a,b=1)=>new Q(a,b),Z=[q(0),q(0)],I=[q(0),q(1)],one=[q(1),q(0)],add=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],mul=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],scl=(a,b)=>a.map(x=>x.mul(b)),sum=a=>a.reduce(add,Z),dot=(k,U)=>sum(k.map((j,i)=>scl(U[i],j))),rdot=(a,b)=>a[0].mul(b[0]).add(a[1].mul(b[1])),ndot=(U,V)=>U.reduce((s,u,i)=>s.add(rdot(u,V[i])),q(0));

// Exact algebra check of b'' at arbitrary pair states (not PDE realizations).
let seed=881n;const rand=()=>{seed=(1103515245n*seed+12345n)%2147483648n;return q(seed%23n-11n)};
let n=0;for(let i=0;i<512;i++){let rho=q(1+i%17,1+i%5),q0=rand(),v1=rand(),v2=rand(),k=v1.mul(v1).add(v2.mul(v2)),F0=rand(),F1=rand(),F2=rand(),J0=rand(),b=q0.neg().div(rho),vF=v1.mul(F1).add(v2.mul(F2));
let qprime=F0.add(k.div(rho)),bprime=b.mul(b).sub(qprime.div(rho));
let kprime=vF.mul(2).sub(q0.mul(k).mul(2).div(rho));
let qpp=J0.add(vF.div(rho)).add(kprime.div(rho)).sub(k.mul(q0).div(rho.mul(rho)));
let direct=b.mul(bprime).mul(2).sub(qpp.div(rho)).add(qprime.mul(q0).div(rho.mul(rho)));
let reduced=b.mul(bprime).mul(3).sub(b.mul(b).mul(b)).sub(J0.div(rho)).sub(vF.mul(3).div(rho.mul(rho))).sub(b.mul(k).mul(3).div(rho.mul(rho)));
if(direct.str()!==reduced.str())throw Error('bpp');n++;
}
console.log(JSON.stringify({assertions:n}));
