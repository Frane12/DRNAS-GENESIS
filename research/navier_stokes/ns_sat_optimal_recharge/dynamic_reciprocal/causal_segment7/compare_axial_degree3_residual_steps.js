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


const parse=s=>{let [a,b]=s.split('/');return new Q(a,b)},raw={"M1":["850016533983/125000000000","1271177610937/62500000000","2093063131747/25000000000","81183301678927/250000000000"],"M2":["489819831693/31250000000","454524997793/6250000000","93413486467369/250000000000","44426464351627/25000000000"],"R0":["0/1","0/1","0/1","2408776041/12500000","176064933169/1000000000","398032117711/1000000000","635635493041/1000000000"],"R1":["0/1","0/1","0/1","316507834573/500000000","706258270631/1000000000","842635818509/500000000","580590185293/200000000"]},M1=raw.M1.map(parse),M2=raw.M2.map(parse),R0=raw.R0.map(parse),R1=raw.R1.map(parse),pow=(x,n)=>{let r=q(1);for(let i=0;i<n;i++)r=r.mul(x);return r},ceilTo=(z,S=1000000000000000n)=>new Q((z.n*S+z.d-1n)/z.d,S);
function run(step,useStrain=true){let t=q(0),E=q(0),X=q(0),n=0;for(let i=0;i<100000;i++){let b=t.add(step),alpha=useStrain?M1.reduce((a,x,j)=>a.add(x.mul(pow(b,j))),q(0)):q(0),B=useStrain?M2.reduce((a,x,j)=>a.add(x.mul(pow(b,j))),q(0)):q(0),I0=q(0),I1=q(0);for(let j=3;j<=6;j++){let z=pow(b,j+1).sub(pow(t,j+1)).div(j+1);I0=I0.add(R0[j].mul(z));I1=I1.add(R1[j].mul(z))}let En=ceilTo(E.add(I0).div(q(1).sub(alpha.mul(step)))),Xn=ceilTo(X.add(B.mul(step).mul(En)).add(I1).div(q(1).sub(alpha.mul(step).mul(2))));if(!Xn.le(q(1,16000).sub(q(1,1000000000))))break;t=b;E=En;X=Xn;n++}return {step:Number(step.n)/Number(step.d),time:Number(t.n)/Number(t.d),E:Number(E.n)/Number(E.d),X:Number(X.n)/Number(X.d),slabs:n,useStrain}}
let results=[run(q(1,10000)),run(q(1,20000)),run(q(1,100000)),run(q(1,100000),false)];
console.log(JSON.stringify(results));
