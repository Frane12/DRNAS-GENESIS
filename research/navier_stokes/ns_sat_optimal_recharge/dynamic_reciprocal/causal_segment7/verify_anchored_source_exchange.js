// Exact signed exchange and geometric bounds for enlarged compact strong-source sector.
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=(a,b)=>b?g(b,a%b):(a<0n?-a:a),v=g(n,d);this.n=n/v;this.d=d/v}add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}mul(b){return new Q(this.n*b.n,this.d*b.d)}div(b){return new Q(this.n*b.d,this.d*b.n)}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}eq(b){return this.n===b.n&&this.d===b.d}le(b){return this.n*b.d<=b.n*this.d}}
const q=(n,d=1)=>new Q(n,d),zero=q(0),one=q(1);
let count=0;function check(x){if(!x)throw Error('failed exact signed test '+count);count++}
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let rnd=()=>q(rng(21)-10,1+rng(10));
for(let t=0;t<512;t++){const N=5, u=Array.from({length:N},()=>[rnd(),rnd(),rnd()]),v=Array.from({length:N},()=>[rnd(),rnd(),rnd()]),Kpos=Array.from({length:2},()=>Array.from({length:27},rnd));let direct=zero,paired=zero;
 for(let x=0;x<N;x++)for(let z of [-2,-1,1,2]){let y=(x-z+N)%N,d=u[y].map((a,i)=>a.sub(u[x][i])),norm=d.reduce((s,a)=>s.add(a.mul(a)),zero);if(norm.le(q(Math.abs(z),2)))continue; // exact even mask under x,z exchange
   for(let a=0;a<3;a++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){let k=Kpos[Math.abs(z)-1][9*a+3*i+j].mul(q(z>0?1:-1)),stress=k.mul(d[i]).mul(d[j]);direct=direct.add(stress.mul(v[x][a]));paired=paired.add(stress.mul(v[x][a].sub(v[y][a])).div(q(2)));}
 }check(direct.eq(paired));
 let s=q(1+rng(100),100),Q0=q(1+rng(1000));check(one.add(s.mul(Q0)).le(q(2).mul(Q0.pow(2))));
 let x=q(1+rng(200),100);let m=x.pow(2).le(one)?x.pow(2):one;check(m.le(x));
 let l=q(1+rng(20),100),L=l.add(q(rng(30),100));let integral=l.pow(2).div(q(6)).add(L.pow(2).sub(l.pow(2)).div(q(2)));check(integral.le(L.pow(2).div(q(2))));
 let r=q(1+rng(100),100),Q1=q(1+rng(100));let factor=Q1.pow(2).mul(Q1.pow(2).mul(r).add(Q1));check(factor.eq(Q1.pow(3).mul(one.add(r.mul(Q1)))));
}
console.log(count+" exact signed exchange, cap and kernel power assertions passed");
