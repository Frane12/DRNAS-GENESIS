// Independent 2D3C exact Fourier recurrence. Periodic rational jet, then local R3 signs by independent localization theorem.
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const z=Q(0),o=Q(1),qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>Q(-a[0],a[1]),qs=(a,b)=>qa(a,qn(b)),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,j)=>Q(a[0]**BigInt(j),a[1]**BigInt(j)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],str=a=>a[0]+"/"+a[1],pos=a=>a[0]>0n;
const eps=Q(1),h=Q(5,4),nu=Q(7849800,1219392661);const C=[new Map([[-2,qn(qd(h,Q(2)))],[-1,qn(qd(eps,Q(2)))],[0,Q(-1)],[1,qd(eps,Q(2))],[2,qn(qd(h,Q(2)))]])];
const get=(m,j)=>m.get(j)||z,bin=[[1],[1,1],[1,2,1]];
for(let r=0;r<2;r++){let M=new Map();for(let j=-3-r;j<=3+r;j++){let v=z;for(let k=0;k<=r;k++){let d=qs(get(C[r-k],j-1),get(C[r-k],j+1));v=qa(v,qm(Q(bin[r][k]),qm(pow(qn(nu),k),d)))}v=qs(qm(Q(-1,2),v),qm(nu,qm(Q(1+j*j),get(C[r],j))));if(!eq(v,z))M.set(j,v)}C.push(M)}
function mom(k,r){let out=qm(Q(1,2),pow(qm(Q(-2),nu),r));for(let a=0;a<=r;a++)for(let[j,v]of C[a])out=qa(out,qm(Q(bin[r][a],2),qm(Q(BigInt(1+j*j)**BigInt(k)),qm(v,get(C[r-a],j)))));return out;}
const M=Array.from({length:4},(_,j)=>[0,1,2].map(r=>mom(j,r)));
let [[U,Up,Upp],[Z,Zp,Zpp],[A,Ap,App],[B,Bp,Bpp]]=M;
const P=qd(qa(Zp,qm(Q(2),qm(nu,A))),Q(2)),GA=qd(qa(Ap,qm(Q(2),qm(nu,B))),Q(2)),Pp=qd(qa(Zpp,qm(Q(2),qm(nu,Ap))),Q(2)),GAp=qd(qa(App,qm(Q(2),qm(nu,Bp))),Q(2));
const m=qd(A,Z),c=qd(Z,U),b=qd(B,A),gamma=qd(c,m),del=qs(m,c),p=qd(P,Z),g=qd(GA,A),j=qa(qs(b,qm(Q(2),c)),qm(c,gamma)),n=qs(g,qm(nu,qm(c,qs(Q(3),gamma)))),mu=qd(Zp,Z),a1=qd(Ap,A),DQ=qs(a1,qm(Q(5,3),mu)),W=qd(DQ,Z),mup=qs(qd(Zpp,Z),pow(mu,2)),a1p=qs(qd(App,A),pow(a1,2)),DQp=qs(a1p,qm(Q(5,3),mup)),Ws=qd(qs(DQp,qm(mu,DQ)),pow(Z,2));
const cp=qd(qs(Zp,qm(c,Up)),U),mp=qd(qs(Ap,qm(m,Zp)),Z),gp=qs(qd(GAp,A),qm(g,a1)),gammap=qd(qs(cp,qm(gamma,mp)),m),np=qa(qs(gp,qm(nu,qm(cp,qs(Q(3),gamma)))),qm(nu,qm(c,gammap)));
const WJ=qd(qs(qm(Q(2),n),qm(Q(5,3),mu)),Z),WJs=qd(qa(qs(qm(Q(2),np),qm(Q(2),qm(mu,n))),qs(qm(Q(5,3),pow(mu,2)),qm(Q(5,3),mup))),pow(Z,2));
const WJnu=qd(qm(Q(2),qs(qm(Q(5,3),m),qm(c,qs(Q(3),gamma)))),Z);
const AVp=qa(qs(Bp,qm(Q(2),qm(m,Ap))),qm(pow(m,2),Zp)),JDp=qa(qm(Zp,pow(del,2)),qm(Q(2),qm(Z,qm(del,qs(mp,cp))))),ell=qd(qs(qm(U,B),qm(Z,A)),qs(qm(U,A),pow(Z,2))),So=qs(GA,qm(ell,P)),full=qs(n,qm(nu,j));
const targetWJs=Q(699352433777487020195676160n,12085342169029860464822703693n),targetWJnu=Q(156082260608n,405469434825n);
if(!eq(WJ,z)||!eq(WJs,targetWJs)||!eq(WJnu,targetWJnu))throw Error("WJ boundary mismatch");
if(![W,Ws,Zp,Ap,AVp,JDp,n,qn(So)].every(pos))throw Error("sign");
const bp=qs(qd(Bp,A),qm(b,a1)),jp=qa(qs(bp,qm(qs(Q(2),gamma),cp)),qm(c,gammap)),WJs_direct=qa(Ws,qd(qm(Q(2),qm(nu,qs(qs(jp,cp),qm(mu,qs(j,c))))),pow(Z,2)));
if(!eq(WJs,WJs_direct))throw Error("direct vs protected mismatch");
console.log(JSON.stringify(Object.fromEntries(Object.entries({U,Z,A,B,P,GA,nu,Zp,Ap,Bp,Pp,GAp,W,Ws,WJ,WJs,WJnu,AVp,JDp,So,n,full,j,WJs_direct}).map(([k,v])=>[k,str(v)])),null,2));
