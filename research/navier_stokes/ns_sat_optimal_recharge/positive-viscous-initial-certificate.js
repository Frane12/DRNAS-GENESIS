const fs=require('node:fs'),path=require('node:path');const modes=JSON.parse(fs.readFileSync(path.join(__dirname,'positive-viscous-initial-modes.json'),'utf8'));const run=(modes)=>{
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t;}return a||1n};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g]};
const plus=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),times=(a,b)=>R(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]];
const C=(re=0n,im=0n)=>[R(re),R(im)],cz=a=>a[0][0]===0n&&a[1][0]===0n;
const ca=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],cn=a=>[neg(a[0]),neg(a[1])],cm=(a,b)=>[plus(times(a[0],b[0]),neg(times(a[1],b[1]))),plus(times(a[0],b[1]),times(a[1],b[0]))],cs=(a,b)=>[times(a[0],b),times(a[1],b)];
const key=k=>k.join(','),kvec=k=>k.split(',').map(Number),Z=()=>new Map(),get=(a,k)=>a.get(k)||C(),set=(a,k,v)=>{if(cz(v))a.delete(k);else a.set(k,v)};
const add=(a,b)=>{let z=new Map(a);for(let[k,v]of b)set(z,k,ca(get(z,k),v));return z},scale=(a,r)=>{let z=Z();for(let[k,v]of a)set(z,k,cs(v,r));return z},sub=(a,b)=>add(a,scale(b,R(-1n)));
const mul=(a,b)=>{let z=Z();for(let[k,v]of a){let i=kvec(k);for(let[l,w]of b){let j=kvec(l),p=key(i.map((x,e)=>x+j[e]));set(z,p,ca(get(z,p),cm(v,w)));}}return z};
const diff=(a,j)=>{let z=Z();for(let[k,v]of a)set(z,k,cm(v,C(0n,BigInt(kvec(k)[j]))));return z},lap=a=>{let z=Z();for(let[k,v]of a){let i=kvec(k);set(z,k,cs(v,R(-i.reduce((s,x)=>s+x*x,0))));}return z};
const sum=arr=>arr.reduce(add,Z()),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const curl=a=>[sub(diff(a[2],1),diff(a[1],2)),sub(diff(a[0],2),diff(a[2],0)),sub(diff(a[1],0),diff(a[0],1))],grad=a=>[0,1,2].map(j=>diff(a,j)),div=a=>sum(a.map((x,j)=>diff(x,j))),vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vsub=(a,b)=>a.map((x,i)=>sub(x,b[i])),vs=(a,r)=>a.map(x=>scale(x,r));
const U=[Z(),Z(),Z()];for(let q of modes.u)for(let i=0;i<3;i++){let [r,j]=q.v[i];if(!Number.isInteger(r)||!Number.isInteger(j))throw Error('noninteger input');set(U[i],key(q.k),C(BigInt(r),BigInt(j)));}if(div(U).size)throw Error('not solenoidal');
const W=curl(U),Av=curl(W),R2=dot(W,W),e=scale(dot(U,U),R(1n,2n)), E=get(e,'0,0,0')[0],Z0=get(R2,'0,0,0')[0],m=times(Z0,R(E[1],2n*E[0])),nu=R(67n,116700n);
const Dp=scale(sum([0,1,2].flatMap(i=>[0,1,2].map(j=>mul(diff(U[j],i),diff(U[i],j))))),R(-1n));
if(!cz(get(Dp,'0,0,0')))throw Error('Poisson mean');let p=Z();for(let[k,v]of Dp){let q=kvec(k).reduce((s,x)=>s+x*x,0);set(p,k,cs(v,R(-1n,BigInt(q))));}
const gp=grad(p),c=vsub(Av,vs(U,m)),L=cross(U,W),v=vsub(L,vs(c,times(R(2n),nu))),f=add(Dp,scale(p,m));
const raw=sub(dot(v,grad(f)),dot(c,cross(gp,W))),interior=add(scale(mul(Dp,sub(R2,dot(U,Av))),R(-1n)),mul(p,add(dot(Av,Av),dot(W,W.map(lap)))));
const flux=vsub(v.map(x=>mul(f,x)),cross(W,c).map(x=>mul(p,x))),point=sub(sub(raw,interior),div(flux));
const HessW=W.map((_,i)=>sum(W.map((w,j)=>mul(diff(gp[i],j),w)))),hess=dot(W,HessW),reduced=sub(mul(Dp,sub(dot(U,Av),scale(R2,R(1n,2n)))),hess);
const negSq=scale(mul(Dp,Dp),R(-1n)),mix=scale(mul(Dp,lap(e)),R(-1n)),trace=sub(scale(mul(Dp,R2),R(1n,2n)),hess);
const weight=Z();set(weight,'0,0,0',C(1n));for(let k of ['1,1,1','-1,-1,-1'])set(weight,k,[R(1n,10n),R(0n)]);
const int=a=>{let v=get(a,'0,0,0');if(v[1][0])throw Error('imaginary integral');return v[0].map(String).join('/')};

const lapU=U.map(lap);
const viscStrain=sum([0,1,2].flatMap(i=>[0,1,2].map(j=>scale(mul(mul(W[i],W[j]),diff(lapU[i],j)),nu))));
const vflux=vs(vsub(W.map(w=>mul(dot(Av,W),w)),Av.map(a=>mul(scale(R2,R(1n,2n)),a))),nu);
const defect=add(viscStrain,div(vflux));

const Sm=[0,1,2].map(i=>[0,1,2].map(j=>scale(add(diff(U[i],j),diff(U[j],i)),R(1n,2n))));
const G=[0,1,2].map(i=>[0,1,2].map(j=>diff(W[i],j)));
const multiplyM=(a,b)=>a.map(row=>sum(row.map((v,j)=>mul(v,b[j]))));
const SW=multiplyM(Sm,W);
const A1=sum([0,1,2].flatMap(j=>[0,1,2].flatMap(i=>[0,1,2].map(k=>mul(mul(G[i][j],Sm[i][k]),G[k][j])))));
const A2=sum([0,1,2].flatMap(i=>[0,1,2].flatMap(j=>[0,1,2].map(k=>mul(mul(G[i][j],Sm[j][k]),G[i][k])))));
const DLW=W.map(lap),DLW2=dot(DLW,DLW);
const Ut=U.map((ui,i)=>sub(add(scale(dot(U,grad(ui)),R(-1n)),scale(lap(ui),nu)),gp[i]));
const Wt=curl(Ut),St=[0,1,2].map(i=>[0,1,2].map(j=>scale(add(diff(Ut[i],j),diff(Ut[j],i)),R(1n,2n))));
const Pd_direct=add(scale(dot(Wt,SW),R(2n)),dot(W,multiplyM(St,W)));
const Dd_direct=scale(sum([0,1,2].map(j=>dot(W.map(w=>diff(w,j)),Wt.map(w=>diff(w,j))))),times(R(2n),nu));
const Pd_theory=sub(sub(dot(SW,SW),hess),scale(A1,times(R(2n),nu)));
const Dd_theory=sub(scale(sub(A1,A2),times(R(2n),nu)),scale(DLW2,times(R(2n),times(nu,nu))));
const H_direct=sub(Pd_direct,Dd_direct),H_theory=sub(Pd_theory,Dd_theory);
const weighted=int(mul(weight,viscStrain)),boundary=int(dot(grad(weight),vflux));
return {E:E.map(String).join('/'), Z:Z0.map(String).join('/'), P:int(dot(W,SW)), D:int(scale(dot(Av,Av),nu)), H:int(sub(dot(W,SW),scale(dot(Av,Av),nu))), pressureContribution:int(scale(hess,R(-1n))), strainContribution:int(dot(SW,SW)), pointwiseViscFluxDifferenceModes:defect.size,globalViscStrain:int(viscStrain),weighted,weightedBoundary:boundary,weightedDefect:int(sub(mul(weight,viscStrain),dot(grad(weight),vflux))),viscOmegaDirect:int(scale(dot(DLW,SW),times(R(2n),nu))),viscOmegaReduced:int(scale(A1,times(R(-2n),nu))),PprimeDirect:int(Pd_direct),PprimeReduced:int(Pd_theory),DprimeDirect:int(Dd_direct),DprimeReduced:int(Dd_theory),HprimeDirect:int(H_direct),HprimeReduced:int(H_theory),Pdiff:int(sub(Pd_direct,Pd_theory)),Ddiff:int(sub(Dd_direct,Dd_theory)),Hdiff:int(sub(H_direct,H_theory)),A1:int(A1),A2:int(A2),lapOmega2:int(DLW2)};};const r=run({u:modes});if(!(BigInt(r.H.split('/')[0])>0n&&BigInt(r.viscOmegaDirect.split('/')[0])>0n&&r.globalViscStrain==='0/1'&&r.pointwiseViscFluxDifferenceModes===0&&r.weightedDefect==='0/1'))throw Error('strict sign or flux certificate failed');if(r.Pdiff!=='0/1'||r.Ddiff!=='0/1'||r.Hdiff!=='0/1')throw Error('exact audit failed');console.log(JSON.stringify(r,null,2));
