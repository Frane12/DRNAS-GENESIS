// Exact order-3 jets: raw pressure and rational common-relative numerator, signed one-frame sums.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),bin=[[1],[1,1],[1,2,1],[1,3,3,1]];
class J{constructor(z){this.z=z}add(b){return new J(this.z.map((x,i)=>x.add(b.z[i])))}sub(b){return new J(this.z.map((x,i)=>x.sub(b.z[i])))}mul(b){return new J(this.z.map((x,i)=>this.z.slice(0,i+1).reduce((s,y,j)=>s.add(y.mul(b.z[i-j]).mul(f(bin[i][j]))),zero)))}inv(){let a=[one.div(this.z[0])];for(let i=1;i<=3;i++)a.push(zero.sub(this.z.slice(1,i+1).reduce((s,x,j)=>s.add(x.mul(a[i-j-1]).mul(f(bin[i][j+1]))),zero)).div(this.z[0]));return new J(a)}div(b){return this.mul(b.inv())}sq(){return this.mul(this)}}
const c=x=>new J([f(x),zero,zero,zero]),k=new J([f(13,4),zero,zero,zero]),h=x=>x.mul(x).mul(x).div(x.add(c(1))),hp=x=>c(2).mul(x).sub(c(1)).add(c(1).div(x.add(c(1)).sq()));
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failed');count++}
function rand(){return f(rng(21)-10,1+rng(10))}
for(let i=0;i<512;i++){let u=f(1+rng(20),1+rng(10)),v=u.add(f(1+rng(20),1+rng(10))),U=new J([u,rand(),rand(),rand()]),V=new J([v,rand(),rand(),rand()]),A=new J([rand(),rand(),rand(),rand()]),B=new J([rand(),rand(),rand(),rand()]),q=U.sub(V),M=U.add(V),g=V.sub(U),D=U.add(c(1)).mul(V.add(c(1))),a=hp(U).mul(A).sub(hp(V).mul(B)),e=h(U).sub(h(V)),dA=A.sub(B);
let direct=k.mul(q.mul(a).add(e.mul(dA))),C0=c(4).mul(M.sub(c(1))).mul(D.sq()).add(M.add(c(2)).sq()),N=c(2).mul(g).mul(c(2).mul(D.sq()).sub(M).sub(c(2))),P=k.mul(q).div(c(2).mul(D.sq())),F0=C0.mul(dA).sub(N.mul(A.add(B).div(c(2)))),split=P.mul(F0);
for(let j=0;j<=3;j++)check(direct.z[j].eq(split.z[j]));
let eight=a.z.reduce((s,x,i)=>s.add(x.mul(q.z[3-i]).mul(f(bin[3][i]))),zero).add(e.z.reduce((s,x,i)=>s.add(x.mul(dA.z[3-i]).mul(f(bin[3][i]))),zero)).mul(k.z[0]);
check(eight.eq(direct.z[3]));}

console.log(count+' exact checks passed');
