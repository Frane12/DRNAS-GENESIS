// Exact polynomial Gaussian integration; no sampling, no pressure approximation.
"use strict";
const abs=n=>n<0n?-n:n;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n;};
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);this.n=n/g;this.d=d/g;}
 add(v){return new Q(this.n*v.d+v.n*this.d,this.d*v.d)}
 neg(){return new Q(-this.n,this.d)}
 sub(v){return this.add(v.neg())}
 mul(v){return new Q(this.n*v.n,this.d*v.d)}
 div(v){return new Q(this.n*v.d,this.d*v.n)}
 eq(v){return this.n===v.n&&this.d===v.d}
 toString(){return this.d===1n?`${this.n}`:`${this.n}/${this.d}`}
}
const q=(n,d=1)=>new Q(n,d);
const zero=q(0),one=q(1);
const key=e=>e.join(",");
const exp=k=>k.split(",").map(Number);
function put(P,e,v){let k=key(e);let c=(P.get(k)||zero).add(v);if(c.n===0n)P.delete(k);else P.set(k,c);}
const mono=(e,c=one)=>{let P=new Map;put(P,e,c);return P};
function add(...Ps){let P=new Map;for(let R of Ps)for(let [k,v]of R)put(P,exp(k),v);return P}
function scale(P,c){let R=new Map;for(let [k,v]of P)put(R,exp(k),v.mul(c));return R}
function mul(P,R){let S=new Map;for(let [k,v]of P)for(let [l,w]of R){let e=exp(k),f=exp(l);put(S,e.map((x,i)=>x+f[i]),v.mul(w));}return S}
function derivative(P,i){let R=new Map;for(let [k,v]of P){let e=exp(k);if(e[i]){let n=e[i]--;put(R,e,v.mul(q(n)))}}return R}
const ix=[0,1,2], xs=ix.map(i=>mono(ix.map(j=>i===j?1:0)));
const Gd=(P,i)=>add(derivative(P,i),scale(mul(xs[i],P),q(-1)));
const L=P=>scale(add(...ix.map(i=>Gd(Gd(P,i),i))),q(-1));
const dot=(u,v)=>add(...ix.map(i=>mul(u[i],v[i])));
const sq=u=>dot(u,u);

let checks=0;function ck(b){if(!b)throw Error("identity mismatch "+checks);checks++;}
function integ(P,twoa){let sum=zero;for(let [k,v]of P){let e=exp(k);if(e.some(x=>x%2))continue;let m=one;for(let n of e)for(let j=1;j<=n/2;j++)m=m.mul(q(2*j-1,twoa));sum=sum.add(v.mul(m))}return sum}
const D2=(P,i)=>add(derivative(P,i),scale(mul(xs[i],P),q(-2)));
const Lg2=P=>scale(add(...ix.map(i=>D2(D2(P,i),i))),q(-1));
const adv=(a,b)=>ix.map(i=>add(...ix.map(j=>mul(a[j],Gd(b[i],j)))));
const J=(P,i)=>add(derivative(P,i),scale(mul(xs[i],P),q(-1,2)));
function herm(P){let R=new Map,I=new Map;for(let [k,v]of P){let e=exp(k),n=e.reduce((a,b)=>a+b,0);let f=mono([0,0,0],v.mul(q(Math.floor(n/2)%2?-1:1)));for(let i of ix)for(let l=0;l<e[i];l++)f=J(f,i);if(n%2)I=add(I,f);else R=add(R,f)}return {R,I}}
function integRadialInverse(P){let sum=zero;for(let [k,v]of P){let e=exp(k);if(e.some(x=>x%2))continue;let m=one;for(let n of e)for(let j=1;j<=n/2;j++)m=m.mul(q(2*j-1));m=m.div(q(e.reduce((a,b)=>a+b,0)+1));sum=sum.add(v.mul(m))}return sum}
const ksq=dot(xs,xs);
function projectedPair(f,g){let raw=zero,pressure=zero;for(let part of ["R","I"]){let fp=f.map(h=>h[part]),gp=g.map(h=>h[part]);raw=raw.add(integ(dot(fp,gp),1));pressure=pressure.add(integRadialInverse(mul(dot(xs,fp),dot(xs,gp))))}
return {raw,pressure,projected:raw.sub(pressure)}}
function at(t){
 const x=xs[0],y=xs[1],z=xs[2];
 const pot=[add(scale(mul(y,z),q(-64)),scale(z,q(192))),scale(mul(x,z),q(192)),add(scale(mul(x,y),q(128).add(t)),scale(mul(z,z),q(-64)),scale(x,q(192)))];
 const u=[add(Gd(pot[2],1),scale(Gd(pot[1],2),q(-1))),add(Gd(pot[0],2),scale(Gd(pot[2],0),q(-1))),add(Gd(pot[1],0),scale(Gd(pot[0],1),q(-1)))];
 ck(add(...ix.map(i=>Gd(u[i],i))).size===0);
 const Lu=u.map(L), L2u=Lu.map(L), L3u=L2u.map(L);
 const C=adv(u,u);
 const U=integ(sq(u),2),Z=integ(dot(u,Lu),2),A=integ(sq(Lu),2),B=integ(dot(Lu,L2u),2),C4=integ(sq(L2u),2),P=integ(scale(dot(C,Lu),q(-1)),3),GA=integ(scale(dot(C,L2u),q(-1)),3),GB=integ(scale(dot(C,L3u),q(-1)),3);
 ck(Z.eq(integ(add(...u.flatMap(p=>ix.map(i=>mul(Gd(p,i),Gd(p,i))))),2)));
 ck(B.eq(integ(add(...Lu.flatMap(p=>ix.map(i=>mul(Gd(p,i),Gd(p,i))))),2)));
 const makeK=(j,v)=>ix.map(k=>add(scale(add(...ix.map(i=>mul(Gd(u[i],k),v[i]))),q(-1)),adv(u,v)[k],scale(j===1?Lg2(C[k]):Lg2(Lg2(C[k])),q(-1))));
 const K1=makeK(1,Lu),K2=makeK(2,L2u);
 ck(integ(dot(u,K1),3).eq(P.mul(q(3))));ck(integ(dot(u,K2),3).eq(GA.mul(q(3))));
 const visc1=integ(dot(Lu,K1),3),visc2=integ(dot(Lu,K2),3);
 const dv=(v,w,Ljw,Ljv)=>scale(add(dot(adv(v,u),Ljw),dot(adv(u,v),Ljw),dot(C,Ljv)),q(-1));
 ck(visc1.eq(integ(dv(Lu,u,Lu,L2u),3)));ck(visc2.eq(integ(dv(Lu,u,L2u,L3u),3)));
 const FC=C.map(herm), FK1=K1.map(herm), FK2=K2.map(herm);
 const R1=projectedPair(FC,FK1),R2=projectedPair(FC,FK2);
 ck(R1.raw.eq(integ(dot(C,K1),4)));ck(R2.raw.eq(integ(dot(C,K2),4)));
 ck(projectedPair(FC,FC).raw.eq(integ(sq(C),4)));ck(projectedPair(FC,FC).projected.n>=0n);
 ck(projectedPair(FK1,FC).projected.eq(R1.projected));ck(projectedPair(FK2,FC).projected.eq(R2.projected));
 return {U,Z,A,B,C4,P,GA,GB,visc1,visc2,J1:R1.projected,J2:R2.projected,raw1:R1.raw,raw2:R2.raw,long1:R1.pressure,long2:R2.pressure}
}
// Each returned value polynomial in t of degree <=4. Interpolate exactly in
// Newton falling-factorial basis at 0,1,2,3,4; additionally verify at t=5.
let pts=Array.from({length:6},(_,i)=>at(q(i)));
const keys=Object.keys(pts[0]),coef={};
function interpolate(vals){let c=[],a=vals.slice();for(let j=0;j<a.length;){c.push(a[0]);a=a.slice(1).map((v,i)=>v.sub(a[i]));}return c}
function evalQ(c,t){let s=zero,p=one;for(let j=0;j<c.length;j++){if(j)p=p.mul(t.sub(q(j-1))).div(q(j));s=s.add(c[j].mul(p));}return s}
for(let k of keys){coef[k]=interpolate(pts.slice(0,5).map(r=>r[k]));ck(evalQ(coef[k],q(5)).eq(pts[5][k]));}
function min(xs){return xs.reduce((a,b)=>a.n*b.d<b.n*a.d?a:b)}
function max(xs){return xs.reduce((a,b)=>a.n*b.d>b.n*a.d?a:b)}
class I {constructor(a,b=a){if(a.n*b.d>b.n*a.d)throw Error("interval order");this.a=a;this.b=b}
add(v){return new I(this.a.add(v.a),this.b.add(v.b))}neg(){return new I(this.b.neg(),this.a.neg())}
sub(v){return this.add(v.neg())}mul(v){let c=[this.a.mul(v.a),this.a.mul(v.b),this.b.mul(v.a),this.b.mul(v.b)];return new I(min(c),max(c))}
div(v){if(v.a.n<=0n&&v.b.n>=0n)throw Error("interval contains zero");return this.mul(new I(one.div(v.b),one.div(v.a)))}
pow(n){let a=ii(1);for(let j=0;j<n;j++)a=a.mul(this);return a}}
const ii=(n,d=1)=>new I(q(n,d)),Izero=ii(0),Ione=ii(1);
function evalI(c,t){let s=Izero,p=Ione;for(let j=0;j<c.length;j++){if(j)p=p.mul(t.sub(ii(j-1))).div(ii(j));s=s.add(new I(c[j]).mul(p));}return s}
function derive(t){let x={};for(let k of keys)x[k]=evalI(coef[k],t);
 let{U,Z,A,B,C4,P,GA,GB,visc1,visc2,J1,J2}=x;
 let s=B.div(A).sub(ii(3).mul(A.div(Z))).div(GA.div(A).sub(ii(3).mul(P.div(Z))));
 let Zd=ii(2).mul(s.mul(P).sub(A)),Ad=ii(2).mul(s.mul(GA).sub(B)),Bd=ii(2).mul(s.mul(GB).sub(C4));
 let D=Ad.div(A).sub(ii(3).mul(Zd.div(Z))),DB=Bd.div(B).sub(ii(5).mul(Zd.div(Z)));
 let pg1a=s.mul(visc1).neg(),pg2a=s.mul(visc2).neg(),pg1b=s.pow(2).mul(ii(27,32)).mul(J1).neg(),pg2b=s.pow(2).mul(ii(27,32)).mul(J2).neg();
 let known=Bd.mul(ii(-2)).div(A).add(Ad.mul(ii(6)).div(Z)).sub(Ad.div(A).pow(2)).add(ii(3).mul(Zd.div(Z).pow(2)));
 let Dpa=known.add(pg2a.mul(ii(2)).div(A)).sub(pg1a.mul(ii(6)).div(Z));
 let Dpb=pg2b.mul(ii(2)).div(A).sub(pg1b.mul(ii(6)).div(Z));
 const sqrt2=new I(q(1414213562373095048n,1000000000000000000n),q(1414213562373095049n,1000000000000000000n));
 ck(sqrt2.a.mul(sqrt2.a).sub(q(2)).n<0n);ck(sqrt2.b.mul(sqrt2.b).sub(q(2)).n>0n);
 const Dprime=Dpa.add(Dpb.mul(sqrt2));
 const m=A.div(Z),c=Z.div(U),Del=m.sub(c),V=B.div(A).sub(m),gamma=c.div(m),Ud=Z.mul(ii(-2)),AVd=Bd.sub(ii(2).mul(m).mul(Ad)).add(m.pow(2).mul(Zd)),JDd=Zd.mul(Del.pow(2)).add(ii(2).mul(Z).mul(Del).mul(Ad.sub(m.mul(Zd)).div(Z).sub(Zd.sub(c.mul(Ud)).div(U)))),j=V.add(Del.pow(2).div(m)),ell=U.mul(B).sub(Z.mul(A)).div(U.mul(A).sub(Z.pow(2))),So=GA.sub(ell.mul(P)),n=s.mul(GA).div(A).sub(c.mul(ii(3).sub(gamma))),net=n.sub(j);
 return {...x,s,Zd,Ad,Bd,D,DB,Dpa,Dpb,Dprime,pg1a,pg1b,pg2a,pg2b,m,c,Del,V,AVd,JDd,j,So,n,net};
}
function floorScaled(q,p){let num=q.n*10n**BigInt(p),a=num/q.d;if(num<0n&&num%q.d!==0n)a--;return a}
function ceilScaled(q,p){return -floorScaled(q.neg(),p)}
function fmt(n,p){let sign=n<0n?"-":"",ss=abs(n).toString().padStart(p+1,"0");return sign+ss.slice(0,-p)+"."+ss.slice(-p)}
function dec(I,p=12){return [fmt(floorScaled(I.a,p),p),fmt(ceilScaled(I.b,p),p)]}
let lo=q(105545049,536870912),hi=q(211090099,1073741824);
let r=derive(new I(lo,hi)),a=derive(new I(lo)),b=derive(new I(hi));
ck(a.D.a.n===0n&&a.D.b.n===0n);ck(b.D.a.n===0n&&b.D.b.n===0n);
ck(a.DB.b.n<0n&&b.DB.a.n>0n);ck(r.s.a.n>0n);ck(r.Zd.a.n>0n);ck(r.Ad.a.n>0n);ck(r.Dprime.a.n>0n);for(let key of ['AVd','JDd','So','n','net'])ck(r[key].a.n>0n);
console.log(JSON.stringify({checks,bracket:[lo.toString(),hi.toString()],DBlo:dec(a.DB,15),DBhi:dec(b.DB,15),values:Object.fromEntries(Object.keys(r).map(k=>[k,dec(r[k])])),DprimeSign:r.Dprime.a.n>0n?1:r.Dprime.b.n<0n?-1:0,scope:"Exact polynomial-in-t full Leray pressure Gaussian jet, rational interval including DB root."}));
