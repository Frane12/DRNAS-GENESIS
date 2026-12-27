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
const x=xs[0],y=xs[1],z=xs[2],x2=mul(x,x),y2=mul(y,y);
const u=[add(x,scale(mul(x,y2),q(-1))),add(mul(y,x2),scale(y,q(-1)),mul(z,x2)),scale(mul(y,x2),q(-1))];
let checks=0;function ck(b){if(!b)throw Error("identity mismatch");checks++;}
function integ(P,twoa){let sum=zero;for(let [k,v]of P){let e=exp(k);if(e.some(x=>x%2))continue;let m=one;for(let n of e)for(let j=1;j<=n/2;j++)m=m.mul(q(2*j-1,twoa));sum=sum.add(v.mul(m))}return sum}
const div=add(...ix.map(i=>Gd(u[i],i)));ck(div.size===0);
const Lu=u.map(L), L2u=Lu.map(L), L3u=L2u.map(L);
const C=u.map((_,i)=>add(...ix.map(j=>mul(u[j],Gd(u[i],j)))));
const Ppoly=scale(dot(C,Lu),q(-1)),GApoly=scale(dot(C,L2u),q(-1));
const U=integ(sq(u),2),Z=integ(dot(u,Lu),2),A=integ(sq(Lu),2),B=integ(dot(Lu,L2u),2);
const P=integ(Ppoly,3),GA=integ(GApoly,3),GB=integ(scale(dot(C,L3u),q(-1)),3),C4=integ(sq(L2u),2);
ck(U.eq(q(3,2)));ck(Z.eq(q(23,4)));ck(A.eq(q(241,8)));ck(B.eq(q(3105,16)));
ck(P.eq(q(4,27)));ck(GA.eq(q(32,27)));
ck(Z.eq(integ(add(...u.flatMap(p=>ix.map(i=>mul(Gd(p,i),Gd(p,i))))),2)));
ck(B.eq(integ(add(...Lu.flatMap(p=>ix.map(i=>mul(Gd(p,i),Gd(p,i))))),2)));
// β*(2/3)^(3/2)/ν = cβ:
const kappa=Z.mul(q(2)).div(U);
const bscale=kappa.mul(Z).add(A.mul(q(2))).div(P.mul(q(2)));
const zNS=P.mul(q(2)).mul(bscale).sub(A.mul(q(2)));
const aNS=GA.mul(q(2)).mul(bscale).sub(B.mul(q(2)));
const zreq=kappa.mul(Z),areq=kappa.mul(A).mul(q(3)),def=aNS.sub(areq);
ck(kappa.eq(q(23,3)));ck(bscale.eq(q(2817,8)));ck(zNS.eq(zreq));ck(def.eq(q(-739,3)));
const m=A.div(Z),V=B.div(A).sub(m);
const CN=GA.mul(bscale).div(A).sub(P.mul(bscale).div(Z));
const D=CN.sub(V);
ck(D.eq(aNS.div(A).sub(zNS.div(Z)).div(q(2))));
const Dreq=kappa;
ck(D.sub(Dreq).eq(def.div(A).div(q(2))));
const Dnew=aNS.div(A).sub(zNS.div(Z).mul(q(3)));
ck(Dnew.eq(q(-5912,723)));
const bNS=GB.mul(q(2)).mul(bscale).sub(C4.mul(q(2))),breq=B.mul(q(5)).mul(kappa);
ck(Dnew.eq(def.div(A)));
// Known non-second-derivative portion of Dnew′/ν² after scaling β
const DprimeKnown=bNS.mul(q(-2)).div(A).sub(aNS.div(A).mul(aNS.div(A))).add(aNS.mul(q(6)).div(Z)).add(zNS.div(Z).mul(zNS.div(Z)).mul(q(3)));
console.log(JSON.stringify({checks,U:U.toString(),Z:Z.toString(),A:A.toString(),B:B.toString(),P:P.toString(),GA:GA.toString(),kappaOverNu:kappa.toString(),betaTimes23PowerOverNu:bscale.toString(),ZprimeNS:zNS.toString(),ZprimeReq:zreq.toString(),AprimeNS:aNS.toString(),AprimeReq:areq.toString(),AprimeDefect:def.toString(),GB:GB.toString(),C4:C4.toString(),BprimeNS:bNS.toString(),BprimeReq:breq.toString(),DnewOverNu:Dnew.toString(),DprimeKnownOverNu2:DprimeKnown.toString(),m:m.toString(),V:V.toString(),CNOverNu:CN.toString(),DOverNu:D.toString(),DreqOverNu:Dreq.toString(),DdefectOverNu:D.sub(Dreq).toString(),scope:"Exact initial Gaussian moment/compatibility arithmetic; no PDE trajectory or true second derivative asserted"}));
// Full pressure-containing temporal derivative of G_j: integrate derivatives off u_t.
// K_j=−(Du)^T L^j u+(u·∇)L^j u−L^j(u·∇u), quadratic Gaussian.
const D2=(P,i)=>add(derivative(P,i),scale(mul(xs[i],P),q(-2)));
const Lg2=P=>scale(add(...ix.map(i=>D2(D2(P,i),i))),q(-1));
const adv=(a,b)=>ix.map(i=>add(...ix.map(j=>mul(a[j],Gd(b[i],j)))));
const makeK=(j,v)=>ix.map(k=>add(scale(add(...ix.map(i=>mul(Gd(u[i],k),v[i]))),q(-1)),adv(u,v)[k],scale(j===1?Lg2(C[k]):Lg2(Lg2(C[k])),q(-1))));
const Kj1=makeK(1,Lu),Kj2=makeK(2,L2u);
ck(integ(dot(u,Kj1),3).eq(P.mul(q(3))));
ck(integ(dot(u,Kj2),3).eq(GA.mul(q(3))));
// Independent directional derivative with local cubic, v=Lu.
const L3_forCheck=L2u.map(L);
const direct=(v,w,Ljw,Ljv)=>scale(add(dot(adv(v,u),Ljw),dot(adv(u,v),Ljw),dot(C,Ljv)),q(-1));
const visc1=integ(dot(Lu,Kj1),3),visc2=integ(dot(Lu,Kj2),3);
ck(visc1.eq(integ(direct(Lu,u,Lu,L2u),3)));ck(visc2.eq(integ(direct(Lu,u,L2u,L3_forCheck),3)));
// Hermite Fourier polynomials: for odd real p, Fourier[e^-r² p]=i 2^-3/2 e^-k²/4 * f(p).
const J=(P,i)=>add(derivative(P,i),scale(mul(xs[i],P),q(-1,2)));
function hermOdd(P){let R=new Map;for(let [k,v]of P){let e=exp(k),n=e.reduce((a,b)=>a+b,0);ck(n%2===1);let f=mono([0,0,0],v.mul(q(((n-1)/2)%2?-1:1)));for(let i of ix)for(let l=0;l<e[i];l++)f=J(f,i);R=add(R,f)}return R}
const FC=C.map(hermOdd),FK1=Kj1.map(hermOdd),FK2=Kj2.map(hermOdd);
function integRadialInverse(P){let sum=zero;for(let [k,v]of P){let e=exp(k);if(e.some(x=>x%2))continue;let m=one;for(let n of e)for(let j=1;j<=n/2;j++)m=m.mul(q(2*j-1));m=m.div(q(e.reduce((a,b)=>a+b,0)+1));sum=sum.add(v.mul(m))}return sum}
function projectedPair(f,g){return integ(dot(f,g),1).sub(integRadialInverse(mul(dot(xs,f),dot(xs,g))))}
const pair1=projectedPair(FC,FK1),pair2=projectedPair(FC,FK2);
// Fully independent local/Plancherel normalization check: the Gaussian transforms
// of g² polynomial carry 2^-3/2 each. (2π)^1.5/8=(π/2)^1.5.
ck(integ(dot(FC,FK1),1).eq(integ(dot(C,Kj1),4)));
ck(integ(dot(FC,FK2),1).eq(integ(dot(C,Kj2),4)));
ck(integ(dot(FC,FC),1).eq(integ(sq(C),4)));
ck(projectedPair(FK1,FC).eq(pair1));ck(projectedPair(FK2,FC).eq(pair2));
ck(projectedPair(FC,FC).n>=0n);
const ksq=dot(xs,xs);
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 const mon=mono([2*a,2*b,2*c]);ck(integRadialInverse(mul(ksq,mon)).eq(integ(mon,1)));
}
const raw1=integ(dot(FC,FK1),1),raw2=integ(dot(FC,FK2),1);
const pressure1=integRadialInverse(mul(dot(xs,FC),dot(xs,FK1))),pressure2=integRadialInverse(mul(dot(xs,FC),dot(xs,FK2)));
ck(raw1.sub(pressure1).eq(pair1));ck(raw2.sub(pressure2).eq(pair2));
// Since β (2/3)^(3/2)/ν = bscale, G_j′/(ν² β² π^1.5) = a_j + b_j sqrt(2).
const beta2OverNu2=bscale.mul(bscale).mul(q(27,8));
const pg1a=visc1.mul(bscale).neg(),pg2a=visc2.mul(bscale).neg();
const pg1b=pair1.mul(beta2OverNu2).div(q(4)).neg(),pg2b=pair2.mul(beta2OverNu2).div(q(4)).neg();
const DprimeA=DprimeKnown.add(pg2a.mul(q(2)).div(A)).sub(pg1a.mul(q(6)).div(Z));
const DprimeB=pg2b.mul(q(2)).div(A).sub(pg1b.mul(q(6)).div(Z));
function signSqrt2(a,b){if(a.n===0n)return b.n>0n?1:b.n<0n?-1:0;if(b.n===0n)return a.n>0n?1:-1; if(a.n>0n&&b.n>0n)return 1;if(a.n<0n&&b.n<0n)return -1;let r=a.mul(a).sub(b.mul(b).mul(q(2)));return r.n===0n?0:r.n>0n?(a.n>0n?1:-1):(b.n>0n?1:-1)}
const sign=signSqrt2(DprimeA,DprimeB);
console.log(JSON.stringify({checks,visc1:visc1.toString(),visc2:visc2.toString(),projectedFourierPair1:pair1.toString(),projectedFourierPair2:pair2.toString(),PprimeNormalized:{rational:pg1a.toString(),sqrt2:pg1b.toString()},GAprimeNormalized:{rational:pg2a.toString(),sqrt2:pg2b.toString()},rawFourier1:raw1.toString(),rawFourier2:raw2.toString(),pressureLongitudinal1:pressure1.toString(),pressureLongitudinal2:pressure2.toString(),DprimeOverNu2:{rational:DprimeA.toString(),sqrt2:DprimeB.toString(),sign},scope:"Exact full Leray pressure projection at the Gaussian initial field. Rational Gaussian integrals and radial 1/|k|² factor."}));
const ds=GA.div(A).sub(P.div(Z).mul(q(3))).mul(q(2)),dc=A.div(Z).mul(q(6)).sub(B.div(A).mul(q(2)));
const polyConst=C4.mul(q(4)).div(A).sub(B.mul(q(12)).div(Z)).sub(B.mul(B).mul(q(4)).div(A.mul(A))).add(A.mul(A).mul(q(12)).div(Z.mul(Z)));
const polyLin=visc2.mul(q(-2)).div(A).add(visc1.mul(q(6)).div(Z)).sub(GB.mul(q(4)).div(A)).add(GA.mul(q(12)).div(Z)).add(GA.mul(B).mul(q(8)).div(A.mul(A))).sub(P.mul(A).mul(q(24)).div(Z.mul(Z)));
const polySq=GA.mul(GA).mul(q(-4)).div(A.mul(A)).add(P.mul(P).mul(q(12)).div(Z.mul(Z)));
const polySqSqrt=pair2.mul(q(-27,16)).div(A).add(pair1.mul(q(81,16)).div(Z));
ck(dc.add(ds.mul(bscale)).eq(Dnew));
ck(polyConst.add(polyLin.mul(bscale)).add(polySq.mul(bscale.mul(bscale))).eq(DprimeA));
ck(polySqSqrt.mul(bscale.mul(bscale)).eq(DprimeB));
ck(polyLin.n>0n&&polySq.n>0n&&polySqSqrt.n>0n);
ck(polyConst.add(polyLin.mul(A.div(P))).n>0n);
console.log(JSON.stringify({checks,Dlinear:{s:ds.toString(),constant:dc.toString(),sZero:dc.neg().div(ds).toString()},activeRecord_sThreshold:A.div(P).toString(),DprimePolynomial:{constant:polyConst.toString(),linear:polyLin.toString(),quadraticRational:polySq.toString(),quadraticSqrt2:polySqSqrt.toString()},DprimePositiveOnActiveInitialGrowth:true}));

