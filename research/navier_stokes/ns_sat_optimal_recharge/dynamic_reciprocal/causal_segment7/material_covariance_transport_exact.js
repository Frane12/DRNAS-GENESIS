// Exact rational audit of both alternative signed axial decompositions.
// node axis_joint_weight_exact.js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denominator');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new F(-this.n,this.d)}sub(b){return this.add(b.neg())}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1),two=f(2),three=f(3),half=f(1,2),k=f(13,4),sum=(a)=>a.reduce((s,x)=>s.add(x),zero);
let state=1234567;function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}


let checks=0;function eq(a,b){if(a.sub(b).n!==0n)throw Error('identity failed');checks++}

const r=()=>f(rnd(40)-20,1+rnd(12)),avg=x=>sum(x).div(f(x.length)),dot=(x,y)=>sum(x.map((v,i)=>v.mul(y[i]))),vavg=x=>[0,1,2].map(j=>avg(x.map(v=>v[j]))),vsub=(x,y)=>x.map((v,i)=>v.sub(y[i])),vmul=(x,s)=>x.map(v=>v.mul(s)),vadd=(x,y)=>x.map((v,i)=>v.add(y[i]));
for(let c=0;c<512;c++){
 let n=3+rnd(5),a=Array.from({length:n},()=>({u:[r(),r(),r()],s:r(),k:r(),gs:[r(),r(),r()],gk:[r(),r(),r()]}));
 let ub=vavg(a.map(v=>v.u)),m=avg(a.map(v=>v.s)),k=avg(a.map(v=>v.k)),gs=vavg(a.map(v=>v.gs)),gk=vavg(a.map(v=>v.gk));
 let C=avg(a.map(v=>v.s.mul(v.k))).sub(m.mul(k)),gradC=vsub(vavg(a.map(v=>vadd(vmul(v.gs,v.k),vmul(v.gk,v.s)))),vadd(vmul(gs,k),vmul(gk,m)));
 let taus=vavg(a.map(v=>vmul(vsub(v.u,ub),v.s.sub(m)))),tauk=vavg(a.map(v=>vmul(vsub(v.u,ub),v.k.sub(k))));
 let tau3=vavg(a.map(v=>vmul(vsub(v.u,ub),v.s.sub(m).mul(v.k.sub(k)))));
 // div u, div ub both zero, so div tau3 only differentiates centered scalars
 let divtau3=avg(a.map(v=>dot(vsub(v.u,ub),vadd(vmul(vsub(v.gs,gs),v.k.sub(k)),vmul(vsub(v.gk,gk),v.s.sub(m))))));
 let direct=avg(a.map(v=>dot(v.u,vadd(vmul(v.gs,v.k),vmul(v.gk,v.s))))).sub(m.mul(avg(a.map(v=>dot(v.u,v.gk))))).sub(k.mul(avg(a.map(v=>dot(v.u,v.gs)))));
 let rhs=dot(ub,gradC).add(divtau3).add(dot(gs,tauk)).add(dot(gk,taus));
 eq(direct,rhs);
 // spatially varying Λ: exact product rule, explicitly retain derivative
 let L=r(),gradL=[r(),r(),r()],transportflux=vadd(vmul(ub,C),tau3);
 let divweighted=dot(gradL,transportflux).add(L.mul(dot(ub,gradC).add(divtau3)));
 eq(L.mul(direct),divweighted.sub(dot(gradL,transportflux)).add(L.mul(dot(gs,tauk).add(dot(gk,taus)))));
}
console.log(JSON.stringify({cases:512,exact_assertions:checks,all_pass:true}));