const fs=require('node:fs');const path=require('node:path');const modes=JSON.parse(fs.readFileSync(path.join(__dirname,'smooth-gate-initial-modes.json'),'utf8'));const run=(modes)=>{
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), cr=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]], addv=(a,b)=>a.map((x,i)=>x+b[i]),sc=(a,s)=>a.map(x=>x*s), norm=a=>dot(a,a),zero=()=>[0,0,0];
const epsilons=[.005,.02,.08],out=[];
const nu=modes.nu,E=modes.E,Z=modes.Z,H=modes.H,N=Z,rho=2*H/Z-nu*Z/E,gamma=nu*Z/E,ell=2*nu*nu*N/E,ellp=ell*(rho+2*gamma),nrate=rho+gamma;
const mat=()=>[zero(),zero(),zero()];
function vals(list,x,y,z,grad){let v=zero(),G=mat();for(let {k,v:c} of list){let o=k[0]*x+k[1]*y+k[2]*z,co=Math.cos(o),si=Math.sin(o);for(let a=0;a<3;a++){let re=c[a][0]*co-c[a][1]*si,im=c[a][0]*si+c[a][1]*co;v[a]+=re;if(grad)for(let j=0;j<3;j++)G[a][j]-=k[j]*im;}}return [v,G]}
const curlModes=list=>list.map(({k,v})=>{let re=v.map(z=>z[0]),im=v.map(z=>z[1]),a=cr(k,im),b=cr(k,re);return {k,v:a.map((x,i)=>[-x,b[i]])}});
const omm=curlModes(modes.u),otm=curlModes(modes.ut);
const f=(x,e)=>x<=0?0:x<e?x*x/(2*e):x-e/2,fp=(x,e)=>x<=0?0:x<e?x/e:1, fpp=(x,e)=>x>0&&x<e?1/e:0;
for(let n of [16,24,32,48]){let sums={chi:0,eta:0,volC:0};let rows=epsilons.flatMap(e=>['chi','eta'].map(which=>({e,which,S:0,Sdot:0,source:0,normalizer:0,cutoff:0,boundary:0,advection:0,integralDefect:0})));
for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){let x=i*2*Math.PI/n,y=j*2*Math.PI/n,z=k*2*Math.PI/n;
let [u,gu]=vals(modes.u,x,y,z,true),[w,gw]=vals(omm,x,y,z,true),[ut]=vals(modes.ut,x,y,z,false),[wt]=vals(otm,x,y,z,false),[gp]=vals(modes.gradp,x,y,z,false);
let r2=norm(w),u2=norm(u),s=u2-ell,L=cr(u,w),Lt=addv(cr(ut,w),cr(u,wt)),chi=norm(L)-ell*r2,eta=s*r2;
let W=zero(),pu=zero(),pomega=zero(),gx=zero(),ge=zero();let nGu=0,nGw=0,nGL=0,crossGrad=zero(),gradU2=zero(),gradR2=zero();
for(let a=0;a<3;a++){let p=gu.map(v=>v[a]),q=gw.map(v=>v[a]),dl=addv(cr(p,w),cr(u,q));nGu+=norm(p);nGw+=norm(q);nGL+=norm(dl);crossGrad=addv(crossGrad,cr(p,q));gradU2[a]=2*dot(u,p);gradR2[a]=2*dot(w,q);gx[a]=(2*dot(L,dl)-ell*gradR2[a])/(N*N);ge[a]=(r2*gradU2[a]+s*gradR2[a])/(N*N);for(let b=0;b<3;b++)W[b]+=(gu[b][a]+gu[a][b])*.5*w[a];}
const QL=addv(addv(sc(cr(gp,w),-1),cr(u,W)),sc(crossGrad,-2*nu));
let Qchi=2*dot(L,QL)-2*nu*nGL-2*ell*dot(w,W)+2*nu*ell*nGw;
let Qeta=-2*r2*dot(u,gp)+2*s*dot(w,W)-2*nu*(r2*nGu+s*nGw+dot(gradU2,gradR2));
let chiT=2*dot(L,Lt)-ellp*r2-2*ell*dot(w,wt),etaT=2*dot(u,ut)*r2+s*2*dot(w,wt)-ellp*r2;
let X=chi/(N*N),Y=eta/(N*N),Xt=chiT/(N*N)-2*nrate*X,Yt=etaT/(N*N)-2*nrate*Y;
sums.chi+=Math.max(0,X);sums.eta+=Math.max(0,Y);if(eta>0)sums.volC++;
for(let r of rows){let a=r.which==='chi'?X:Y,at=r.which==='chi'?Xt:Yt,Q=r.which==='chi'?Qchi:Qeta,g=r.which==='chi'?gx:ge, f1=fp(a,r.e),f2=fpp(a,r.e);
let src=f1*Q/(N*N),nr=2*nrate*f1*a,ct=ellp*r2*f1/(N*N),bd=nu*f2*norm(g),adv=f1*dot(u,g);
r.S+=f(a,r.e);r.Sdot+=f1*at;r.source+=src;r.normalizer+=nr;r.cutoff+=ct;r.boundary+=bd;r.advection+=adv;r.integralDefect+=(f1*at-src+nr+ct+bd);}
}
let den=n*n*n;for(let p of Object.keys(sums))sums[p]/=den;for(let r of rows){for(let p of Object.keys(r))if(!['e','which'].includes(p))r[p]/=den;r.gateError=sums[r.which]-r.S;r.bound=r.e*sums.volC/2;r.ledgerResidual=r.Sdot+r.normalizer+r.cutoff+r.boundary-r.source;}out.push({n,sums,rows});
}
return {nu,E,Z,H,N,rho,gamma,ell,ellp,out};};console.log(JSON.stringify(run(modes),null,2));
