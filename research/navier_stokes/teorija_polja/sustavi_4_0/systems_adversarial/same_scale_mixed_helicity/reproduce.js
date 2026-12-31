// Full signed Fourier calculus on periodic box of side 2*pi*m^2.
// No truncation of quadratic products or derivatives. t=0 full NS derivative.
const add=(a,b)=>a.map((v,i)=>v+b[i]), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0), scale=(a,s)=>a.map(v=>v*s);
const sum=(a,b)=>[a[0]+b[0],a[1]+b[1]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], cs=(a,s)=>[a[0]*s,a[1]*s], I=a=>[-a[1],a[0]];
const zero=()=>[[0,0],[0,0],[0,0]];
function put(M,k,v){const id=k.join(','),a=M.get(id);if(a) a.v=a.v.map((x,i)=>sum(x,v[i]));else M.set(id,{k,v});}
function plus(A,B,s=1){const C=new Map;for(const {k,v} of A.values())put(C,k,v);for(const {k,v} of B.values())put(C,k,v.map(x=>cs(x,s)));return C;}
function scaleMap(A,s){const C=new Map;for(const {k,v} of A.values())put(C,k,v.map(x=>cs(x,s)));return C;}
function project(A,m,Q=false){const C=new Map;for(const {k,v} of A.values()){let d=dot(k,k),q=d?scale(k,1/d).reduce((a,c,i)=>sum(a,cs(v[i],c)),[0,0]):[0,0];put(C,k,v.map((x,i)=>Q?cs(q,k[i]):sum(x,cs(q,-k[i]))));}return C;}
function adv(A,B,m){const C=new Map;for(const a of A.values())for(const b of B.values()){
let kb=b.k.map(x=>x/m**2), f=I(a.v.reduce((s,x,i)=>sum(s,cs(x,kb[i])),[0,0]));
put(C,add(a.k,b.k),b.v.map(x=>mul(f,x)));
}return C;}
function lap(A,m){const C=new Map;for(const {k,v} of A.values())put(C,k,v.map(x=>cs(x,-dot(k,k)/m**4)));return C;}
function inner(A,B){let s=0;for(const a of A.values()){const b=B.get(a.k.join(','));if(b)for(let i=0;i<3;i++)s+=dot(a.v[i],b.v[i]);}return s;}
function scalarDot(A,B){const M=new Map;for(const a of A.values())for(const b of B.values()){const k=add(a.k,b.k),id=k.join(','),v=a.v.reduce((s,x,i)=>sum(s,mul(x,b.v[i])),[0,0]);M.set(id,{k,v:sum(M.get(id)?.v??[0,0],v)});}return M;}
function scalarVec(A,B){const C=new Map;for(const a of A.values())for(const b of B.values())put(C,add(a.k,b.k),b.v.map(x=>mul(a.v,x)));return C;}
function initial(m,beta1,beta2,amp){const W=new Map;
for(let carrier=0;carrier<2;carrier++)for(const a of [-1,1])for(const b of [-1,1])for(const c of [-1,1]){
const k=carrier===0?[a*m*m,b*m,c]:[b*m,a*m*m,c],kx=k[0]/m**2,ky=k[1]/m**2;
const coef=amp/8, beta=carrier===0?beta1:beta2;
put(W,k,[[0,-ky*coef],[0,kx*coef],[beta*coef,0]]);
}return project(W,m);}
function calc(m,beta1,beta2,amp=3,nu=1){
const u=initial(m,beta1,beta2,amp),c=adv(u,u,m),f=project(c,m),b=scaleMap(project(c,m,true),-1);
const ut=plus(scaleMap(lap(u,m),nu),f,-1),ct=plus(adv(ut,u,m),adv(u,ut,m)),ft=project(ct,m),bt=scaleMap(project(ct,m,true),-1);
const jerk=plus(plus(bt,adv(u,b,m)),lap(b,m),-nu);
const r2=scalarDot(u,u),q=scalarVec(r2,u),qt=plus(scaleMap(scalarVec(scalarDot(u,ut),u),2),scalarVec(r2,ut));
const moment=inner(q,u)/4, J=-inner(q,b), Jp=-inner(qt,b)-inner(q,bt);
return {m,eps:1/m,beta1,beta2,amplitude:amp,nu,modes:u.size,forceL2:Math.sqrt(inner(f,f)),pressureL2:Math.sqrt(inner(b,b)),pressureMaterialJerkL2:Math.sqrt(inner(jerk,jerk)),J4:J,J4prime:Jp,moment,normalizedJ4:(J)/moment,normalizedJ4prime:Jp/moment,identityError:J+inner(q,f),derivativeIdentityError:Jp+inner(qt,f)+inner(q,ft),energyNonlinear:inner(u,f),divMax:Math.max(...Array.from(u.values(),({k,v})=>Math.hypot(...v.reduce((s,x,i)=>sum(s,cs(x,k[i]/m**2)),[0,0]))))};
}
const results=[];for(const m of [2,4,8,16,32])for(const betas of [[0.5,0.5],[0.5,-0.5]])results.push(calc(m,...betas));
console.log(JSON.stringify(results,null,2));
