// Exact rational audit of both alternative signed axial decompositions.
// node axis_joint_weight_exact.js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denominator');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new F(-this.n,this.d)}sub(b){return this.add(b.neg())}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),k=f(13,4),sum=(a)=>a.reduce((s,x)=>s.add(x),zero);
let state=1234567;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}
const h=s=>s.pow(3).div(s.add(one));
const hp=s=>two.mul(s).sub(one).add(one.div(s.add(one).pow(2)));
let checks=0;function eq(a,b){if(a.sub(b).n!==0n)throw Error('identity failed');checks++}
for(let i=0;i<512;i++){
 let U=f(1+rnd(50),1+rnd(10)),g=f(1+rnd(50),1+rnd(10)),V=U.add(g),M=U.add(V),rho=f(1+rnd(50),1+rnd(10)),b=g.div(rho);
 let Q=f(rnd(40),1+rnd(10)),a=f(rnd(80)-40,1+rnd(10)),v=f(rnd(80)-40,1+rnd(10)),mp=f(rnd(80)-40,1+rnd(10)),mv=f(rnd(80)-40,1+rnd(10));
 let Ce=h(V).sub(h(U)).div(g),dh=hp(V).sub(hp(U)),Ph=hp(U).add(hp(V)).mul(half),G=Ce.add(Ph).sub(g.mul(dh).div(two.mul(M)));
 let Fp=rho.mul(half.mul(b.pow(2)).add(Q).sub(a)),Fv=rho.mul(v);
 let S=k.mul(Ce).mul(b.pow(2)).div(rho),Zc=rho.mul(b.pow(2)).mul(half),W=two.mul(k).mul(Ce).div(rho.pow(2));
 let split=(F,m)=>{let AU=m.add(F.mul(half)),AV=m.sub(F.mul(half)),A=two.mul(U.mul(AU).add(V.mul(AV))),dc=hp(V).mul(AV).sub(hp(U).mul(AU)).add(Ce.mul(F)).div(g),B=k.mul(g).mul(hp(V).mul(AV).sub(hp(U).mul(AU)).sub(Ce.mul(F))),C=k.mul(b).div(rho.pow(2)).mul(dh.div(two.mul(M))).mul(A);eq(B,k.mul(g).mul(dh.div(two.mul(M)).mul(A).sub(F.mul(G))));return {dc,B,C}};
 let p=split(Fp,mp),z=split(Fv,mv);
 let total=p.B.add(z.B).div(rho.pow(3)).add(three.mul(b).mul(S));
 let Wdot=two.mul(k).div(rho.pow(2)).mul(p.dc.add(z.dc).add(two.mul(b).mul(Ce)));
 let Zdot=rho.mul(b).mul(a.sub(Q).sub(v));
 eq(S,W.mul(Zc));eq(total,Wdot.mul(Zc).add(W.mul(Zdot)));
 eq(total,sum([p.C,z.C,k.mul(b).div(rho).mul(three.mul(Ce).sub(G.mul(half))).mul(b.pow(2)),k.mul(b).div(rho).mul(G).mul(a.sub(Q).sub(v))]));
 if(G.sub(Ce).n<0n)throw Error('G<Ce');checks++;
}
console.log(JSON.stringify({cases:512,exact_assertions:checks,all_pass:true}));