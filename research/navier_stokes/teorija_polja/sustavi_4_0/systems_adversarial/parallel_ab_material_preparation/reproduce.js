// Standalone Node.js reference; exact Fourier zero mode and finite periodic controls.
// Usage: node reproduce.js exact | shear | tube | partition
function exact(){
const zero=()=>({e:0,a:new Map()});
const key=(x,y)=>x+","+y;
const put=(r,k,x,y)=>{const a=r.a.get(k)||[0n,0n];let b=[a[0]+x,a[1]+y];if(b[0]||b[1])r.a.set(k,b);else r.a.delete(k)};
function add(...ps){let e=Math.max(0,...ps.map(p=>p.e)),r={e,a:new Map()};for(const p of ps)for(const[k,[x,y]]of p.a){let s=1n<<BigInt(e-p.e);put(r,k,s*x,s*y)}return r}
function mul(p,q){let r={e:p.e+q.e,a:new Map()};for(const[k,[x,y]]of p.a)for(const[l,[a,b]]of q.a){let [kx,ky]=k.split(",").map(Number),[lx,ly]=l.split(",").map(Number);put(r,key(kx+lx,ky+ly),x*a-y*b,x*b+y*a)}return r}
function scale(p,n){let r={e:p.e,a:new Map()};for(const[k,[x,y]]of p.a)put(r,k,BigInt(n)*x,BigInt(n)*y); return r}
function diff(p,d){let r={e:p.e,a:new Map()};for(const[k,[x,y]]of p.a){let f=BigInt(k.split(",")[d]);put(r,k,-f*y,f*x)}return r}
function trig(x,y,sine){let r={e:1,a:new Map()};put(r,key(x,y),sine?0n:1n,sine?-1n:0n);put(r,key(-x,-y),sine?0n:1n,sine?1n:0n);return r}
const cos=(x,y)=>trig(x,y,false),sin=(x,y)=>trig(x,y,true),dot=(p,q)=>add(...p.map((x,i)=>mul(x,q[i])));const mean=p=>{let [a,b]=p.a.get("0,0")||[0n,0n];if(b!==0n)throw Error("complex mean");let den=1n<<BigInt(p.e);while(den>1n&&a%2n===0n){a/=2n;den/=2n}return a.toString()+"/"+den.toString()};
let rows=[];
for(let s of [1,-1]){
 let w=s===1?add(cos(1,0),cos(0,1),scale(cos(1,1),-1)):add(cos(1,0),scale(cos(1,1),-1),cos(1,-1));
 let u=[sin(0,1),sin(1,0),w],b=[scale(mul(sin(1,0),cos(0,1)),-1),scale(mul(cos(1,0),sin(0,1)),-1),zero()];
 let ux=u.map(p=>diff(p,0)),uy=u.map(p=>diff(p,1)),c=ux.map((p,i)=>add(mul(u[0],p),mul(u[1],uy[i])));
 let u2=dot(u,u),ub=dot(u,b),uc=dot(u,c),p=add(mul(u2,dot(b,b)),scale(mul(ub,ub),2)),tr=add(mul(u2,dot(c,b)),scale(mul(uc,ub),2));
 let d=add(scale(mul(add(dot(ux,ux),dot(uy,uy)),ub),2),scale(add(mul(dot(u,ux),dot(ux,b)),mul(dot(u,uy),dot(uy,b))),4));
 rows.push([mean(scale(mul(u2,ub),-1)),mean(p),mean(tr),mean(d)])
}
return rows;
}

function run(N,dt,T,nu,a,A,kind=0){
 const n=2*N+1,sz=n*n,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 let w=new Float64Array(sz);
 if(kind===0){w[idx(1,0)]=A/2;w[idx(-1,0)]=A/2;}
 else if(kind===1){w[idx(1,1)]=A/2;w[idx(-1,-1)]=A/2;}
 else {w[idx(1,0)]=A/2;w[idx(-1,0)]=A/2;w[idx(1,1)]=-A/2;w[idx(-1,-1)]=-A/2;}
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;
 let ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const rhs=(w,t,o)=>{const aT=a*Math.exp(-nu*t);for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]-.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)));};
 const conv=(w,kx,ky)=>{let s=0;for(let[x,y,i]of ks)s+=w[i]*get(w,kx-x,ky-y);return s;};
 // sin x sin y(cos x+cos y)=1/4(cos(2x-y)-cos(2x+y)+cos(x-2y)-cos(x+2y))
 const observ=(w,t)=>{let z=a*a*Math.exp(-2*nu*t)/2,tail=0;for(let[x,y,i]of ks){z+=.5*(x*x+y*y)*w[i]*w[i];if(Math.max(Math.abs(x),Math.abs(y))>=N-1)tail+=w[i]*w[i]}let zt=new Float64Array(sz);rhs(w,t,zt);let zd=-nu*a*a*Math.exp(-2*nu*t);for(let[x,y,i]of ks)zd+=(x*x+y*y)*w[i]*zt[i];let J=a*a*a*Math.exp(-3*nu*t)*.25*(conv(w,2,-1)-conv(w,2,1)+conv(w,1,-2)-conv(w,1,2));return {t,z,zd,J,tail}};
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz);let rows=[];let step=0;
 for(;step<=Math.round(T/dt);step++){let t=step*dt;if(step%Math.max(1,Math.round(.01/dt))===0)rows.push(observ(w,t));if(step===Math.round(T/dt))break;rhs(w,t,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,t+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,t+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,t+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6}
 const z0=rows[0].z;let min=rows.reduce((a,b)=>a.z<b.z?a:b),max=rows.reduce((a,b)=>a.z>b.z?a:b);return {z0,min,max,rows}
}

function tube(aspect,eps,dt=0.0025,M=20,T=1,a=1,nu=.02){
 const n=M*M,x=new Float64Array(n),y=new Float64Array(n),sq=Math.SQRT2;let id=0;
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){
 let r=eps*(-1+2*(i+.5)/M),s=eps*aspect*(-1+2*(j+.5)/M);x[id]=(r+s)/sq;y[id]=(r-s)/sq;id++;
 }
 const U=t=>a*Math.exp(-nu*t),lam=t=>a*(-Math.expm1(-nu*t))/nu,obs=t=>{let v=0;for(let i=0;i<n;i++)v+=Math.sin(x[i])*Math.sin(y[i])*(Math.cos(x[i])+Math.cos(y[i]));return {t,work:a**3*Math.exp(-3*nu*t)*v/n/eps**2,linear:a**3*Math.exp(-3*nu*t)*(Math.exp(2*lam(t))-aspect**2*Math.exp(-2*lam(t)))/3}};
 let rows=[];for(let k=0;k<=Math.round(T/dt);k++){let t=k*dt;rows.push(obs(t));if(k===Math.round(T/dt))break;let A=U(t),B=U(t+dt/2),C=U(t+dt);for(let i=0;i<n;i++){let xx=x[i],yy=y[i];let ax=A*Math.sin(yy),ay=A*Math.sin(xx);let bx=B*Math.sin(yy+dt*ay/2),by=B*Math.sin(xx+dt*ax/2);let cx=B*Math.sin(yy+dt*by/2),cy=B*Math.sin(xx+dt*bx/2);let dx=C*Math.sin(yy+dt*cy),dy=C*Math.sin(xx+dt*cx);x[i]+=dt*(ax+2*bx+2*cx+dx)/6;y[i]+=dt*(ay+2*by+2*cy+dy)/6}}
 let crossing=null;for(let i=0;i<rows.length-1;i++){let x=rows[i],y=rows[i+1];if(x.work<0&&y.work>=0){crossing=x.t+(y.t-x.t)*(-x.work)/(y.work-x.work);break}}
 return {aspect,eps,dt,M,initial:rows[0],mid:rows[Math.round(.5/dt)],final:rows.at(-1),crossing,prediction:aspect>1?-Math.log1p(-nu*Math.log(aspect)/(2*a))/nu:0,rows}
}

function partition(eps,dt=.0025,M=24,T=1,a=1,nu=.02){
 const sq=Math.SQRT2,A=t=>a*Math.exp(-nu*t);
 const vel=(r,s,t)=>{let x=(r+s)/sq,y=(r-s)/sq,h=A(t);return [h*(Math.sin(y)+Math.sin(x))/sq,h*(Math.sin(y)-Math.sin(x))/sq]};
 function advance(p,t){let [r,s]=p,[ar,as]=vel(r,s,t),[br,bs]=vel(r+dt*ar/2,s+dt*as/2,t+dt/2),[cr,cs]=vel(r+dt*br/2,s+dt*bs/2,t+dt/2),[dr,ds]=vel(r+dt*cr,s+dt*cs,t+dt);p[0]+=dt*(ar+2*br+2*cr+dr)/6;p[1]+=dt*(as+2*bs+2*cs+ds)/6}
 const ranges=[[-1,1],[-2,-1],[1,2]];
 let zones=ranges.map(([l,h])=>{let points=[];for(let i=0;i<M;i++)for(let j=0;j<M;j++)points.push([eps*(-1+2*(i+.5)/M),eps*(l+(h-l)*(j+.5)/M)]);
 let corners=[[-eps,l*eps],[eps,l*eps],[eps,h*eps],[-eps,h*eps]], edges=[];for(let e=0;e<4;e++){let p=corners[e],q=corners[(e+1)%4],pts=[];for(let i=0;i<=M;i++)pts.push([p[0]+(q[0]-p[0])*i/M,p[1]+(q[1]-p[1])*i/M]);edges.push(pts)}return {points,edges,area:2*(h-l)*eps**2};});
 let rows=[];
 function obs(t){let h=A(t),vals=zones.map(z=>{let sum=0,ur=0,us=0,gr=0,gs=0;for(let [r,s]of z.points){let x=(r+s)/sq,y=(r-s)/sq;sum+=h**3*Math.sin(x)*Math.sin(y)*(Math.cos(x)+Math.cos(y));let v=vel(r,s,t),gx=-h*h*Math.sin(x)*Math.cos(y),gy=-h*h*Math.cos(x)*Math.sin(y);ur+=v[0];us+=v[1];gr+=(gx+gy)/sq;gs+=(gx-gy)/sq;}let np=z.points.length,work=sum/np*z.area;let center=(ur*gr+us*gs)/(np*np)*z.area,rel=work+center;
 let fluxes=z.edges.map(edge=>{let F=0;for(let i=0;i<edge.length-1;i++){let p=edge[i],q=edge[i+1],r=(p[0]+q[0])/2,s=(p[1]+q[1])/2,x=(r+s)/sq,y=(r-s)/sq,[ur,us]=vel(r,s,t),pressure=h*h*(Math.cos(x)*Math.cos(y)-1);F-=pressure*(ur*(q[1]-p[1])-us*(q[0]-p[0]));}return F});
 let flux=fluxes.reduce((s,x)=>s+x,0);return {work:work/eps**4,relative:rel/eps**4,centroid:-center/eps**4,flux:flux/eps**4,edges:fluxes.map(x=>x/eps**4)}});
 // central bottom edge shared with lower top; central top shared with upper bottom.
 let shared=vals[0].edges[0]+vals[0].edges[2],opp=vals[1].edges[2]+vals[2].edges[0];
 return {t,central:vals[0].work,wings:vals[1].work+vals[2].work,total:vals.reduce((s,x)=>s+x.work,0),shared,opp,centralRelative:vals[0].relative,wingsRelative:vals[1].relative+vals[2].relative,wingsCentroid:vals[1].centroid+vals[2].centroid,relativeTotal:vals.reduce((s,x)=>s+x.relative,0),centroidTotal:vals.reduce((s,x)=>s+x.centroid,0),closure:Math.max(...vals.map(v=>Math.abs(v.flux-v.work))),cancel:shared+opp};}
 for(let k=0;k<=Math.round(T/dt);k++){let t=k*dt;rows.push(obs(t));if(k===Math.round(T/dt))break;for(let z of zones){for(let p of z.points)advance(p,t);for(let edge of z.edges)for(let p of edge)advance(p,t)}}
 let cross=(key)=>{for(let i=0;i<rows.length-1;i++){let x=rows[i],y=rows[i+1];if(x[key]<-1e-8&&y[key]>=0)return x.t+(y.t-x.t)*(-x[key])/(y[key]-x[key]);}return null};
 return {eps,dt,M,centralTurn:cross("central"),wingsTurn:cross("wings"),totalTurn:cross("total"),predictionWings:-Math.log1p(-nu*Math.log(7)/(4*a))/nu,initial:rows[0],at025:rows[Math.round(.25/dt)],at05:rows[Math.round(.5/dt)],at1:rows.at(-1),maxClosure:Math.max(...rows.map(r=>r.closure)),maxCancel:Math.max(...rows.map(r=>Math.abs(r.cancel))),rows};
}

function longPartition(eps,dt=.0025,M=24,T=1,a=1,nu=.02){
 const sq=Math.SQRT2,A=t=>a*Math.exp(-nu*t);
 const vel=(r,s,t)=>{let x=(r+s)/sq,y=(r-s)/sq,h=A(t);return [h*(Math.sin(y)+Math.sin(x))/sq,h*(Math.sin(y)-Math.sin(x))/sq]};
 function advance(p,t){let [r,s]=p,[ar,as]=vel(r,s,t),[br,bs]=vel(r+dt*ar/2,s+dt*as/2,t+dt/2),[cr,cs]=vel(r+dt*br/2,s+dt*bs/2,t+dt/2),[dr,ds]=vel(r+dt*cr,s+dt*cs,t+dt);p[0]+=dt*(ar+2*br+2*cr+dr)/6;p[1]+=dt*(as+2*bs+2*cs+ds)/6}
 const ranges=[[-1,1],[-2,-1],[1,2]];
 let zones=ranges.map(([l,h])=>{let points=[];for(let i=0;i<M;i++)for(let j=0;j<M;j++)points.push([eps*(-1+2*(i+.5)/M),eps*(l+(h-l)*(j+.5)/M)]);
 let corners=[[-eps,l*eps],[eps,l*eps],[eps,h*eps],[-eps,h*eps]], edges=[];for(let e=0;e<4;e++){let p=corners[e],q=corners[(e+1)%4],pts=[];for(let i=0;i<=M;i++)pts.push([p[0]+(q[0]-p[0])*i/M,p[1]+(q[1]-p[1])*i/M]);edges.push(pts)}return {points,edges,area:2*(h-l)*eps**2};});
 let rows=[];
 function obs(t){let h=A(t),vals=zones.map(z=>{let sum=0,ur=0,us=0,gr=0,gs=0,pot=0;for(let [r,s]of z.points){let x=(r+s)/sq,y=(r-s)/sq;sum+=h**3*Math.sin(x)*Math.sin(y)*(Math.cos(x)+Math.cos(y));pot+=a*a*(Math.cos(x)*Math.cos(y)-1);let v=vel(r,s,t),gx=-h*h*Math.sin(x)*Math.cos(y),gy=-h*h*Math.cos(x)*Math.sin(y);ur+=v[0];us+=v[1];gr+=(gx+gy)/sq;gs+=(gx-gy)/sq;}let np=z.points.length,work=sum/np*z.area;let center=(ur*gr+us*gs)/(np*np)*z.area,rel=work+center;let rawPot=pot/np*z.area,relPot=rawPot+z.area*Math.exp(2*nu*t)*(ur*ur+us*us)/(2*np*np);
 let fluxes=z.edges.map(edge=>{let F=0;for(let i=0;i<edge.length-1;i++){let p=edge[i],q=edge[i+1],r=(p[0]+q[0])/2,s=(p[1]+q[1])/2,x=(r+s)/sq,y=(r-s)/sq,[ur,us]=vel(r,s,t),pressure=h*h*(Math.cos(x)*Math.cos(y)-1);F-=pressure*(ur*(q[1]-p[1])-us*(q[0]-p[0]));}return F});
 let flux=fluxes.reduce((s,x)=>s+x,0);return {work:work/eps**4,relative:rel/eps**4,centroid:-center/eps**4,rawPot:rawPot/eps**4,relPot:relPot/eps**4,flux:flux/eps**4,edges:fluxes.map(x=>x/eps**4)}});
 // central bottom edge shared with lower top; central top shared with upper bottom.
 let shared=vals[0].edges[0]+vals[0].edges[2],opp=vals[1].edges[2]+vals[2].edges[0];
 return {t,central:vals[0].work,wings:vals[1].work+vals[2].work,total:vals.reduce((s,x)=>s+x.work,0),shared,opp,centralRelative:vals[0].relative,wingsRelative:vals[1].relative+vals[2].relative,wingsCentroid:vals[1].centroid+vals[2].centroid,relativeTotal:vals.reduce((s,x)=>s+x.relative,0),centroidTotal:vals.reduce((s,x)=>s+x.centroid,0),rawPotential:vals.reduce((s,x)=>s+x.rawPot,0),relativePotential:vals.reduce((s,x)=>s+x.relPot,0),centralRawPotential:vals[0].rawPot,wingsRawPotential:vals[1].rawPot+vals[2].rawPot,centralRelPotential:vals[0].relPot,wingsRelPotential:vals[1].relPot+vals[2].relPot,closure:Math.max(...vals.map(v=>Math.abs(v.flux-v.work))),cancel:shared+opp};}
 for(let k=0;k<=Math.round(T/dt);k++){let t=k*dt;rows.push(obs(t));if(k===Math.round(T/dt))break;for(let z of zones){for(let p of z.points)advance(p,t);for(let edge of z.edges)for(let p of edge)advance(p,t)}}
 let cross=(key)=>{for(let i=0;i<rows.length-1;i++){let x=rows[i],y=rows[i+1];if(x[key]<-1e-8&&y[key]>=0)return x.t+(y.t-x.t)*(-x[key])/(y[key]-x[key]);}return null};
 return {eps,dt,M,centralTurn:cross("central"),wingsTurn:cross("wings"),totalTurn:cross("total"),predictionWings:-Math.log1p(-nu*Math.log(7)/(4*a))/nu,initial:rows[0],at025:rows[Math.round(.25/dt)],at05:rows[Math.round(.5/dt)],at1:rows.at(-1),maxClosure:Math.max(...rows.map(r=>r.closure)),maxCancel:Math.max(...rows.map(r=>Math.abs(r.cancel))),rows};
}
const mode=process.argv[2]||"exact"; let out;
if(mode==="exact")out=exact();
else if(mode==="shear")out=[[12,.005],[16,.005],[16,.0025],[20,.0025]].map(([N,dt])=>({N,dt,...run(N,dt,2.1,.02,1,3,0)}));
else if(mode==="tube")out=[1,2,4].flatMap(a=>[[.02,.005,16],[.01,.0025,32]].map(([e,d,m])=>tube(a,e,d,m)));
else if(mode==="partition")out=[[.02,.005,16],[.01,.0025,32],[.005,.00125,48]].map(([e,d,m])=>partition(e,d,m));
else if(mode==="long")out=[[.05,.01,16],[.05,.005,24],[.025,.005,24]].map(([e,d,m])=>longPartition(e,d,m,6));
else throw Error("unknown mode");
console.log(JSON.stringify(out,null,2));
