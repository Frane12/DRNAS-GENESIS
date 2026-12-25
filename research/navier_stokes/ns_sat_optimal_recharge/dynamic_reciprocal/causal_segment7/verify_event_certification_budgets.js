// Exact rational interpolation and conditional sign budgets, for frozen numerical centers only.
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}gt(b){return this.n*b.d>b.n*this.d}num(){return Number(this.n)/Number(this.d)}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),half=f(1,2);
function dec(x){let z=String(x),neg=z[0]==='-';if(neg)z=z.slice(1);let [a,b='']=z.split('.');let n=BigInt(a+b);return new F(neg?-n:n,10n**BigInt(b.length))}
let a=dec('.58'.replace(/^\./,'0.')),b=dec('0.59'),fa=dec('0.9556825350480774'),fb=dec('-0.18519732824164148'),d=b.sub(a),s=fb.sub(fa).div(d);
const line=t=>fa.add(s.mul(t.sub(a))),curve=t=>t.sub(a).mul(b.sub(t)).div(two);
let n=0;function check(x){if(!x)throw Error('failed');n++}
const tests=[];
for(let [x,y,M,eps] of [['0.58835','0.58845',297,'0.001'],['0.588375','0.588385',10,'0.0001']]){
 let l=dec(x),r=dec(y),m=f(M),e=dec(eps),L=line(l).sub(e).sub(m.mul(curve(l))),R=zero.sub(line(r)).sub(e).sub(m.mul(curve(r))),trans=zero.sub(s).sub(two.mul(e).div(d)).sub(m.mul(d).div(two));
 check(L.gt(zero));check(R.gt(zero));check(trans.gt(zero));tests.push({l:x,r:y,M,eps,leftMargin:L.num(),rightMargin:R.num(),transverseMargin:trans.num()})
}
// Sharp interpolation bound and derivative bound against exact quadratic test functions.
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
for(let i=0;i<512;i++){let h=f(1+rng(30),1+rng(10)),x=h.mul(f(rng(101),100)),A=f(rng(21)-10,1+rng(10)),B=f(rng(21)-10,1+rng(10)),C=f(rng(21)-10,1+rng(10));let p=t=>A.mul(t).mul(t).add(B.mul(t)).add(C);let sec=p(h).sub(p(zero)).div(h),l=p(zero).add(sec.mul(x));check(p(x).sub(l).eq(A.mul(x).mul(x.sub(h))));let pd=two.mul(A).mul(x).add(B);check(pd.sub(sec).eq(A.mul(two.mul(x).sub(h))));}
let ea=dec('0.72'),eb=dec('0.72625'),ef1=dec('0.7705349234603548'),ef2=dec('0.43247645183349426'),ed=eb.sub(ea),eh=dec('0.752').sub(eb),es=ef2.sub(ef1).div(ed),EL=ef2.add(es.mul(eh)),EC=eh.mul(eh.add(ed)).div(two),EE=dec('0.001').mul(one.add(two.mul(eh).div(ed)));
let upper=EL.add(f(2300).mul(EC)).add(EE);check(zero.gt(upper));check(ef2.sub(dec('0.001')).gt(zero));

console.log(n+' exact assertions passed');
