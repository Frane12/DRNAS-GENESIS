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

const pow=(x,n)=>{let r=q(1);for(let i=0;i<n;i++)r=r.mul(x);return r},fac=n=>{let a=1;for(let i=2;i<=n;i++)a*=i;return a},comb=(n,k)=>fac(n)/(fac(k)*fac(n-k));
let seed=20261225n;const rn=(n=31)=>{seed=(1103515245n*seed+12345n)%2147483648n;return Number(seed%BigInt(n))};
const rand=()=>q(1+rn(31),1+rn(9)),vec=()=>[rn(13)-6,rn(13)-6,rn(13)-6],r=k=>k.map(Math.abs).reduce((a,b)=>a+b,0),check=(z,m)=>{if(!z)throw Error(m)};
let convolution=0,barrier=0,exp=0,interpolation=0;
for(let i=0;i<256;i++){
 let A=Array.from({length:5},()=>({k:vec(),v:rand()})),B=Array.from({length:5},()=>({k:vec(),v:rand()}));
 let moments=(a,j)=>a.map(z=>z.v.mul(BigInt(r(z.k))**BigInt(j))).reduce((a,b)=>a.add(b),q(0));
 let j=rn(6),p=q(0),N=q(0);
 for(let a of A)for(let b of B){let k=a.k.map((v,l)=>v+b.k[l]),w=a.v.mul(b.v).mul(BigInt(r(k))**BigInt(j));p=p.add(w);N=N.add(w.mul(r(b.k)))}
 let bp=q(0),bn=q(0);for(let k=0;k<=j;k++){bp=bp.add(moments(A,k).mul(moments(B,j-k)).mul(comb(j,k)));bn=bn.add(moments(A,k).mul(moments(B,j-k+1)).mul(comb(j,k)))}
 check(p.le(bp)&&N.le(bn),'pressure nonlinear moments');convolution+=2;
 let M=rand(),R=rand(),delta=rand(),nu=rand(),a=delta.div(R.mul(4)),b=nu.div(M.mul(2).add(delta).mul(M.mul(2).add(delta)).mul(32)),h=a.le(b)?a:b;
 check(R.mul(h).le(delta.div(4))&&h.mul(2).div(nu).mul(M.mul(2).add(delta)).mul(M.mul(2).add(delta)).le(q(1,16)),'barrier');barrier+=2;
 let x=q(rn(100),100);let lo=q(0),hi=q(0);for(let j=0;j<=16;j++)lo=lo.add(pow(x,j).div(fac(j)));hi=lo.add(pow(x,17).div(fac(17)).div(q(1).sub(x.div(18))));let lower=lo;for(let j=17;j<=18;j++)lower=lower.add(pow(x,j).div(fac(j)));check(lower.le(hi),'exp tail');exp++;
}
const dec=s=>{let [a,b='']=s.split('.');let neg=a.startsWith('-');if(neg)a=a.slice(1);return q(BigInt((a||'0')+b)*(neg?-1n:1n),10n**BigInt(b.length))};
let a=dec('0.58'),b=dec('0.59'),f0=dec('0.9556825350480774'),f1=dec('-0.18519732824164148'),M=q(297),eps=q(1,1000),s=f1.sub(f0).div(b.sub(a));
function env(t){let l=f0.add(s.mul(t.sub(a))),err=M.mul(t.sub(a)).mul(b.sub(t)).div(2).add(eps);return {t,l,err,lower:l.sub(err),upper:l.add(err)}}
let left=env(dec('0.58835')),right=env(dec('0.58845')),slopeUpper=s.add(M.mul(b.sub(a)).div(2)).add(eps.mul(2).div(b.sub(a)));
check(left.lower.n>0n&&right.upper.n<0n&&slopeUpper.n<0n,'strict four decimal conditional bracket');interpolation+=3;
for(let i=0;i<256;i++){
 let A=rand(),B=rand(),C=rand(),d=rand(),h=d.mul(q(rn(100),100)),f=t=>A.add(B.mul(t)).add(C.mul(t).mul(t)),line=f(q(0)).add(f(d).sub(f(q(0))).mul(h).div(d)),err=C.abs().mul(h).mul(d.sub(h));
 check(f(h).sub(line).abs().eq(err),'sharp quadratic interpolation');interpolation++;
}
const pack=x=>x instanceof Q?{exact:x.n.toString()+'/'+x.d.toString(),preview:Number(x.n)/Number(x.d)}:Array.isArray(x)?x.map(pack):typeof x==='object'?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,pack(v)])):x;
console.log(JSON.stringify(pack({checks:{convolution,barrier,exp,interpolation,total:convolution+barrier+exp+interpolation},conditional_four_decimal:{left,right,slopeUpper,interpolantRoot:a.sub(f0.div(s))}}),null,2));
