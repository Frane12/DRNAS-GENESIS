// Exact rational audit of both alternative signed axial decompositions.
// node axis_joint_weight_exact.js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denominator');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new F(-this.n,this.d)}sub(b){return this.add(b.neg())}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),k=f(13,4),sum=(a)=>a.reduce((s,x)=>s.add(x),zero);
let state=1234567;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}


let checks=0;function eq(a,b){if(a.sub(b).n!==0n)throw Error('identity failed');checks++}

const avg=x=>sum(x).div(f(x.length)),map=(x,y,F)=>x.map((v,i)=>F(v,y[i])),prod=(x,y)=>map(x,y,(a,b)=>a.mul(b)),cov=(x,y)=>avg(prod(x,y)).sub(avg(x).mul(avg(y))),sqr=x=>x.pow(2),norm2=x=>sum(x.map(sqr)),dot=(x,y)=>sum(prod(x,y)),r=()=>f(rnd(40)-20,1+rnd(10));
for(let c=0;c<512;c++){
 let n=3+rnd(5),np=[zero,r(),r()],nu=f(1+rnd(5),1+rnd(15)),rows=[];
 for(let i=0;i<n;i++){
 let G=Array.from({length:3},()=>Array.from({length:3},r));G[2][2]=G[0][0].add(G[1][1]).neg();
 let S=G.map((a,i)=>a.map((v,j)=>v.add(G[j][i]).mul(half))),O=G.map((a,i)=>a.map((v,j)=>v.sub(G[j][i]).mul(half)));
 let s=G[0][0],t=[S[1][0],S[2][0]],omega=[G[2][1].sub(G[1][2]),G[0][2].sub(G[2][0]),G[1][0].sub(G[0][1])],T=[S[1][1].add(s.mul(half)),S[1][2],S[2][1],S[2][2].add(s.mul(half))];
 let tr=sum(G.flatMap((a,i)=>a.map((v,j)=>v.mul(G[j][i])))),P=tr.div(three),k0=r(),lap=r(),slip=r(),kk=r(),K11=k0.sub(P);
 eq(P,s.pow(2).mul(half).add(f(2,3).mul(norm2(t))).add(norm2(T).div(three)).sub(norm2(omega).div(f(6))));
 let direct=dot(G[0],G.map(x=>x[0])).neg().sub(K11).add(nu.mul(lap)).add(two.mul(dot(np,S.map(x=>x[0])))).add(slip);
 let B=norm2(t).div(three).neg().add(norm2(O.map(x=>x[0]))).add(norm2(T).div(three)).sub(norm2(omega).div(f(6))).add(nu.mul(lap)).add(two.mul(dot(np,S.map(x=>x[0])))).add(slip);
 eq(direct,s.pow(2).mul(half).neg().sub(k0).add(B));
 rows.push({s,k:k0,B,ds:direct,dk:kk});
 }
 let s=rows.map(x=>x.s),k0=rows.map(x=>x.k),Bs=rows.map(x=>x.B),ds=rows.map(x=>x.ds),dk=rows.map(x=>x.dk),m=avg(s),a=avg(k0),b=m.neg(),s2=s.map(sqr),k2=k0.map(sqr),C=cov(s,k0),V=cov(s,s),Vk=cov(k0,k0),ss=s.map(x=>x.sub(m).pow(2)),mu=cov(k0,ss),sk=prod(s,k0);
 let ms=avg(ds).add(V),ma=avg(dk).add(C);
 let Vp=two.mul(avg(prod(s,ds))).add(cov(s,s2)).sub(two.mul(m).mul(ms));
 let Cp=avg(prod(ds,k0)).add(avg(prod(s,dk))).add(cov(s,sk)).sub(ms.mul(a)).sub(m.mul(ma));
 let Xp=ma.sub(Vp.mul(half));
 eq(Vp,two.mul(b).mul(V).sub(two.mul(C)).add(two.mul(cov(s,Bs))));
 let rhs=b.mul(C).sub(Vk).add(mu.mul(half)).add(cov(k0,Bs)).add(cov(s,dk));
 eq(Cp,rhs);
 eq(Xp,avg(dk).add(two.mul(C)).sub(b.mul(V)).sub(cov(s,Bs)));
 let sq=avg(map(k0,ss,(x,y)=>x.sub(a).sub(y.sub(V).mul(f(1,4))).pow(2)));
 eq(Vk.neg().add(mu.mul(half)),sq.neg().add(cov(ss,ss).mul(f(1,16))));
}
console.log(JSON.stringify({cases:512,exact_assertions:checks,all_pass:true}));