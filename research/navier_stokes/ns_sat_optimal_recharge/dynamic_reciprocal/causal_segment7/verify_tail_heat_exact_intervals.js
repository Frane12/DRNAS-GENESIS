// Exact rational regression for raw pressure event derivative/conditioning.
// Full NS tangent and certified error bounds are analytic in the companion note;
// this test independently checks their algebra, not PDE existence.
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=(a,b)=>b?g(b,a%b):(a<0n?-a:a),v=g(n,d);this.n=n/v;this.d=d/v}
 add(b){b=toQ(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
 sub(b){b=toQ(b);return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
 mul(b){b=toQ(b);return new Q(this.n*b.n,this.d*b.d)}
 div(b){b=toQ(b);return new Q(this.n*b.d,this.d*b.n)}
 neg(){return new Q(-this.n,this.d)}
 abs(){return this.n<0n?this.neg():this}
 eq(b){b=toQ(b);return this.n===b.n&&this.d===b.d}
 le(b){b=toQ(b);return this.n*b.d<=b.n*this.d}
}
const toQ=x=>x instanceof Q?x:new Q(x);
const q=(n,d=1)=>new Q(n,d);

const Z=[q(0),q(0)],I=[q(0),q(1)],zz=[Z,Z,Z];
const cadd=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],cs=(a,b)=>a.map(x=>x.mul(b)),cm=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],cz=a=>a[0].eq(0)&&a[1].eq(0),ca=a=>a[0].abs().add(a[1].abs()),key=k=>k.join(","),sum=a=>a.reduce(cadd,Z),dot=(k,v)=>sum(v.map((x,j)=>cs(x,k[j]))),norm=k=>k.reduce((a,b)=>a+b*b,0),radius=k=>k.reduce((a,b)=>a+Math.abs(b),0);
function addmode(M,k,v){let a=M.get(key(k))?.v||zz;let b=a.map((z,j)=>cadd(z,v[j]));if(b.every(cz))M.delete(key(k));else M.set(key(k),{k,v:b});}
function plus(A,B,sign=1){let R=new Map();for(let {k,v} of A.values())addmode(R,k,v);for(let {k,v} of B.values())addmode(R,k,v.map(z=>cs(z,sign)));return R}
function initial(){let o=new Map(),abc=[-1,-1,-1,-1],h=-1;
for(let ax of [1,2]){let b=abc[(ax-1)*2],c=abc[(ax-1)*2+1];for(let m of [-1,0,1])for(let s of [-1,1]){let k=[m,0,0];k[ax]=s;let v=[m===0?[q(1),q(0)]:[q(b,4),q(-m*c,4)],Z,Z];v[ax]=cs(v[0],-m*s);addmode(o,k,v)}}
for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1]){let k=[m,i,j],v=[[q(0),q(-m*h,8)],[q(0),q(i*h,16)],[q(0),q(j*h,16)]];addmode(o,k,v)}
return o}
function proj(M){let o=new Map();for(let {k,v} of M.values()){let kk=norm(k),a=dot(k,v),vv=v.map((z,i)=>kk?cadd(z,cs(a,q(-k[i],kk))):z);if(!cz(dot(k,vv)))throw Error('not solenoidal');addmode(o,k,vv)}return o}
function raw(A,B){let o=new Map();for(let {k,v:U} of A.values())for(let {k:l,v:V} of B.values()){let m=k.map((a,i)=>a+l[i]),g=cm(cs(I,-1),dot(l,U));if(!cz(g))addmode(o,m,V.map(v=>cm(g,v)))}return o}
function nonlin(A,B){return proj(raw(A,B))}
function diff(A,nu){let o=new Map();for(let {k,v} of A.values())addmode(o,k,v.map(z=>cs(z,nu.mul(-norm(k)))));return o}
const eq=(a,b)=>plus(a,b,-1).size===0;
let u0=initial(),nu=q(1,1000);if(!eq(u0,proj(u0)))throw Error('bad initial');for(let {k,v} of u0.values()){let w=u0.get(key(k.map(x=>-x)))?.v;if(!w||v.some((z,i)=>!z[0].eq(w[i][0])||!z[1].eq(w[i][1].neg())))throw Error('bad reality');}
function sqrtCeil(z,scale=1000000000n){if(z.n<0n)throw Error('negative');let N=(z.n*scale*scale+z.d-1n)/z.d;if(N===0n)return q(0);let r=1n<<BigInt(Math.ceil(N.toString(2).length/2));let old;do{old=r;r=(r+N/r)/2n}while(r<old);r=old;if(r*r<N)r++;let y=new Q(r,scale);if(!z.le(y.mul(y)))throw Error('sqrt upper');return y}
function l2square(A,j){let sum=q(0);for(let {k,v} of A.values()){let w=BigInt(norm(k))**BigInt(j);for(let z of v)sum=sum.add(z[0].mul(z[0]).add(z[1].mul(z[1])).mul(w));}return sum}

const fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
const pow=(x,n)=>{let r=q(1);for(let i=0;i<n;i++)r=r.mul(x);return r};
function moment(A,j){let sum=q(0);for(let {k,v} of A.values()){let w=BigInt(radius(k))**BigInt(j);for(let z of v)sum=sum.add(ca(z).mul(w));}return sum}
function scaleMode(A,x){let o=new Map();for(let {k,v} of A.values())addmode(o,k,v.map(z=>cs(z,x)));return o}
let p=2,coeff=[u0],cache={};function NN(i,j){let k=i+','+j;if(!(k in cache))cache[k]=nonlin(coeff[i],coeff[j]);return cache[k]}
for(let n=1;n<=p;n++){let x=diff(coeff[n-1],nu);for(let i=0;i<n;i++)x=plus(x,NN(i,n-1-i));coeff.push(scaleMode(x,q(1,n)))}


let t=q(1,1000),v=new Map();for(let i=0;i<coeff.length;i++)v=plus(v,scaleMode(coeff[i],pow(t,i)));let rows=[];
function expalt(x,n){let s=q(0);for(let j=0;j<=n;j++)s=s.add(pow(x,j).mul(j%2?-1:1).div(new Q(fac(j))));return s}
for(let threshold of [q(1,10000000),q(1,1000000000),q(1,100000000000),q(0)]){
 let tail=new Map();for(let {k,v:w} of v.values()){let norm2=w.reduce((x,z)=>x.add(z[0].mul(z[0])).add(z[1].mul(z[1])),q(0));if(!threshold.mul(threshold).le(norm2))tail.set(key(k),{k,v:w})}
 for(let h of [q(1,1000),q(1,250)]){let base=l2square(tail,1),lo=q(0),hi=q(0),errMom=[q(0),q(0),q(0)];
 for(let {k,v:w} of tail.values()){let kk=norm(k),a=h.mul(nu).mul(kk),z=w.reduce((x,y)=>x.add(y[0].mul(y[0])).add(y[1].mul(y[1])),q(0)).mul(kk),x=a.mul(2);
 lo=lo.add(z.mul(expalt(x,5)));hi=hi.add(z.mul(expalt(x,4)));
 let amp=w.reduce((x,y)=>x.add(ca(y)),q(0)),er=pow(a,3).div(6);
 for(let j=0;j<3;j++)errMom[j]=errMom[j].add(amp.mul(BigInt(radius(k))**BigInt(j)).mul(er));}
 if(!lo.le(hi)||!hi.le(base))throw Error('viscous monotonic heat bound failure');
 rows.push({threshold,h,tail:tail.size,baseH1square:base,heatH1squareLo:lo,heatH1squareHi:hi,heatLossLo:base.sub(hi),heatLossHi:base.sub(lo),degree2HeatProxyErrorMoments:errMom})
 }}
const pack=x=>x instanceof Q?{exact:x.n.toString()+'/'+x.d.toString(),preview:Number(x.n)/Number(x.d)}:Array.isArray(x)?x.map(pack):typeof x==='object'?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,pack(v)])):x;let result=pack({t,centerDegree:2,rows});
console.log(JSON.stringify(result));
