// Exact rational audit of both alternative signed axial decompositions.
// node axis_joint_weight_exact.js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denominator');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new F(-this.n,this.d)}sub(b){return this.add(b.neg())}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),k=f(13,4),sum=(a)=>a.reduce((s,x)=>s.add(x),zero);
let state=1234567;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}


let checks=0;function eq(a,b){if(a.sub(b).n!==0n)throw Error('identity failed');checks++}

const dot=(x,y)=>sum(x.map((v,i)=>v.mul(y[i]))),r=()=>f(rnd(40)-20,1+rnd(10)),rndvec=()=>[r(),r(),r()],cross=(x,y)=>[x[1].mul(y[2]).sub(x[2].mul(y[1])),x[2].mul(y[0]).sub(x[0].mul(y[2])),x[0].mul(y[1]).sub(x[1].mul(y[0]))],avg=x=>sum(x).div(f(x.length));
for(let c=0;c<512;c++){
 let K=rndvec();if(dot(K,K).n===0n)K[0]=one;
 let v=cross(K,rndvec()),vi=cross(K,rndvec()),a=r(),b=r(),den=one.add(a.pow(2)).add(b.pow(2)),n=[two.mul(a).div(den),two.mul(b).div(den),one.sub(a.pow(2)).sub(b.pow(2)).div(den)];
 let kn=dot(K,n),nn=n.map((x,i)=>two.mul(K[i]).mul(kn).div(dot(K,K)).sub(x));
 eq(dot(n,n),one);eq(dot(nn,nn),one);eq(dot(K,nn),kn);eq(dot(v,nn),dot(v,n).neg());eq(dot(vi,nn),dot(vi,n).neg());
 let mult=n=>dot(K,n).mul(dot(K,n).pow(2).div(dot(K,K)).sub(f(1,3)));
 eq(mult(n).mul(dot(v,n)).add(mult(nn).mul(dot(v,nn))),zero);
 eq(mult(n).mul(dot(vi,n)).add(mult(nn).mul(dot(vi,nn))),zero);
 let N=3+rnd(5),ss=Array.from({length:N},r),dd=Array.from({length:N},r),gs=Array.from({length:N},rndvec),mean=avg(ss),Dm=avg(dd),gm=[0,1,2].map(j=>avg(gs.map(x=>x[j]))),sq=avg(gs.map(x=>dot(x,x)));
 let Vlap=two.mul(avg(ss.map((x,i)=>x.mul(dd[i]).add(dot(gs[i],gs[i]))))).sub(two.mul(mean.mul(Dm).add(dot(gm,gm))));
 eq(two.mul(avg(ss.map((x,i)=>x.mul(dd[i]))).sub(mean.mul(Dm))),Vlap.sub(two.mul(sq.sub(dot(gm,gm)))));
}
console.log(JSON.stringify({cases:512,exact_assertions:checks,all_pass:true}));