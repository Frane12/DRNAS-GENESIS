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

const Z=[q(0),q(0)],I=[q(0),q(1)],one=[q(1),q(0)],negI=[q(0),q(-1)],zz=[Z,Z,Z];
const cadd=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],cs=(a,b)=>a.map(x=>x.mul(b)),cm=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],cz=a=>a[0].eq(0)&&a[1].eq(0),key=k=>k.join(","),sum=a=>a.reduce(cadd,Z),dot=(k,v)=>sum(v.map((x,j)=>cs(x,k[j]))),norm=k=>k.reduce((a,b)=>a+b*b,0);
function addmode(M,k,v){let a=M.get(key(k))?.v||zz,b=a.map((z,j)=>cadd(z,v[j]));if(b.every(cz))M.delete(key(k));else M.set(key(k),{k,v:b});}
const conj=z=>[z[0],z[1].neg()],Rdot=(a,b)=>a[0].mul(b[0]).add(a[1].mul(b[1]));
let v=new Map();let defs=[[[1,0,1],[Z,one,Z]],[[0,1,0],[one,Z,Z]],[[1,1,1],[I,negI,Z]],[[0,0,1],[one,Z,Z]]];
for(let [k,u] of defs){addmode(v,k,u);addmode(v,k.map(x=>-x),u.map(conj))}
let p=new Map();for(let {k,v:U} of v.values())for(let {k:l,v:V} of v.values()){let m=k.map((x,i)=>x+l[i]),z=cs(cm(dot(k,V),dot(l,U)),-1);let a=p.get(key(m))?.v||Z,b=cadd(a,z);if(cz(b))p.delete(key(m));else p.set(key(m),{k:m,v:b})}
if(p.has("0,0,0"))throw Error("zero Poisson mode");
for(let {k,v:z} of p.values())p.get(key(k)).v=cs(z,q(1,norm(k)));
let sumg=q(0),rows=[];for(let {k,v:U} of v.values()){if(!cz(dot(k,U)))throw Error('solenoidal');let pp=p.get(key(k))?.v||Z,g=cm(cs(I,k[0]),pp),z=Rdot(U[0],g);sumg=sumg.add(z);rows.push({k,p:pp.map(x=>x.n.toString()+'/'+x.d.toString()),v1g1:z.n.toString()+'/'+z.d.toString()})}
if(!sumg.eq(q(-4,3)))throw Error('triad sign');
let result={support:defs.map(x=>x[0]),pressure_modes:p.size,rows,mean_v1g1:sumg.n.toString()+'/'+sumg.d.toString(),leading_pairing_per_m_j:q(-4,9).n.toString()+'/'+q(-4,9).d.toString()};
console.log(JSON.stringify(result,null,2));
