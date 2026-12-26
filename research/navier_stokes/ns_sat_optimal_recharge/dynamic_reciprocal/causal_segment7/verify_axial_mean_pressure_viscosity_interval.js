// Independent exact rational viscosity-endpoint certificate for fixed axial witness.
const fs=require('node:fs');const data=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const w=data.rows[0].witness;
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
function q(x){let[a,b='1']=x.toString().split('/');return simp(BigInt(a),BigInt(b))}
function simp(a,b){if(b<0n){a=-a;b=-b};let d=gcd(a,b);return[a/d,b/d]}
const add=(x,y)=>simp(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>simp(x[0]*y[0],x[1]*y[1]),div=(x,y)=>simp(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>simp(x[0]**BigInt(n),x[1]**BigInt(n)),le=(x,y)=>x[0]*y[1]<=y[0]*x[1],str=x=>x.join('/');
function at(x,n){let s=q(0);for(let i=0;i<n;i++)s=add(s,mul(div(pow(x,2*i+1),q(2*i+1)),q(i%2?-1:1)));let t=add(s,mul(div(pow(x,2*n+1),q(2*n+1)),q(n%2?-1:1)));return le(s,t)?[s,t]:[t,s]}
let a=at(q('1/5'),40),b=at(q('1/239'),20),pi=[sub(mul(a[0],q(16)),mul(b[1],q(4))),sub(mul(a[1],q(16)),mul(b[0],q(4)))],inv=[div(q(1),pi[1]),div(q(1),pi[0])];
function interval(p){let lo=q(0),hi=q(0);for(let i=0;i<p.length;i++){let x=mul(p[i],pow(inv[0],i)),y=mul(p[i],pow(inv[1],i));lo=add(lo,le(x,y)?x:y);hi=add(hi,le(x,y)?y:x)}return[lo,hi]}
let base=w.affine_a_prime[0].map(q),slope=w.affine_a_prime[1].map(q),nu=q(w.nucrit),end=base.map((v,i)=>add(v,mul(slope[i],nu))),zero=interval(base),hi=interval(end),sl=interval(slope);
if(!le(q(9),zero[0])||!le(q(9),hi[0]))throw Error('not certified');
console.log(JSON.stringify({nucrit:w.nucrit,zero:zero.map(str),end:hi.map(str),slope:sl.map(str),strict_lower:9},null,2));
