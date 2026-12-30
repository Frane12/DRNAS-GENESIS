// Rational arithmetic gate for identities and neutral-shell bounds.
// Scalar components suffice for the completed square (sum over vector real/imag parts).
import assert from "node:assert/strict";
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const k=gcd(n,d);this.n=n/k;this.d=d/k}
 add(y){return new Q(this.n*y.d+y.n*this.d,this.d*y.d)}
 sub(y){return this.add(y.neg())}
 neg(){return new Q(-this.n,this.d)}
 mul(y){return new Q(this.n*y.n,this.d*y.d)}
 div(y){return new Q(this.n*y.d,this.d*y.n)}
 sq(){return this.mul(this)}
 le(y){return this.n*y.d<=y.n*this.d}
 eq(y){return this.n===y.n&&this.d===y.d}
}
const q=(n,d=1)=>new Q(n,d),zero=q(0),one=q(1),two=q(2);
const A=93134n,D=100000n,Y=8939n,E=100000n,fn=101248n,fd=100000n;
const B0=(A+D)*D*E**2n,B1=A**2n*Y**2n;
const den=(D**2n*E**2n)**6n*64n*A**3n*(E+2n*Y)**5n;
const constNum=(E+5n*Y)**2n*D**3n*E**3n;
const bin=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
const P=Array(10).fill(0n);
for(let i=0;i<=4;i++)P[i]+=27n*bin(4,i)*den*fd;
for(let i=0;i<=6;i++)P[i+3]-=256n*fn*constNum*bin(6,i)*B0**BigInt(6-i)*B1**BigInt(i);
const transform=(l,h,d)=>{let Q=Array(10).fill(0n);for(let i=0;i<=9;i++)for(let j=0;j<=i;j++)for(let k=0;k<=9-i;k++)Q[j+k]+=P[i]*d**BigInt(9-i)*bin(i,j)*l**BigInt(i-j)*h**BigInt(j)*bin(9-i,k);return Q};
let cert=[],levels=0,min=null;
const rec=(l,h,d,level)=>{const Q=transform(l,h,d);if(Q.every(x=>x>0n)){cert.push([String(l),String(h),String(d)]);levels=Math.max(levels,level);for(let j=0;j<=9;j++){let v=q(Q[j],d**9n*den*fd*bin(9,j));if(min===null||v.le(min))min=v;}return;}if(level>24)throw Error("not certified");rec(2n*l,l+h,2n*d,level+1);rec(l+h,2n*h,2n*d,level+1);};
rec(1n,5n,1n,0);
assert(zero.le(min)&&!min.eq(zero));
assert(q(101248,100000).le(q(2187,2000)));
// Upper bound on best possible uniform factor within this radial moment family.
// At kappa=33/10 stationarity has unique positive root of (49k-75)y²+(14k-35)y+k-5.
const k=q(33,10),lo=q(8961640,100000000),hi=q(8961641,100000000);
const poly=y=>q(49).mul(k).sub(q(75)).mul(y.sq()).add(q(14).mul(k).sub(q(35)).mul(y)).add(k.sub(q(5)));
assert(poly(lo).le(zero)&&zero.le(poly(hi)));
const a=y=>one.add(q(7).mul(y)).div(one.add(q(7).mul(y)).add(q(15).mul(y.sq())));
const al=a(hi),ah=a(lo),pow=(x,n)=>{let v=one;for(let i=0;i<n;i++)v=v.mul(x);return v};
const Mlow=pow(al.add(one).add(k.mul(al.sq()).mul(lo.sq())),6).div(q(64).mul(pow(ah,3))).mul(one.add(q(5).mul(lo)).sq()).div(pow(one.add(two.mul(hi)),5));
assert(Mlow.le(one));
const upper=q(27).mul(pow(k.add(one),4)).div(q(256).mul(pow(k,3)).mul(Mlow));
assert(upper.le(q(1012482,1000000)));
console.log(JSON.stringify({status:"PASS",cert,levels,min:[String(min.n),String(min.d)],lowerFactor:1.01248,upperFactor:1.012482,scope:"this radial Hölder family only"}));
