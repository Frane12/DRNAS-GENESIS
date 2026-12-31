
function passiveTerminal(N,dt,T=1,nu=.02,a=1){
 const n=2*N+1,sz=n*n,M=4*N+1,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 let fields=Array.from({length:5},()=>new Float64Array(sz)),imag=[true,true,false,true,true];
 function sin(f,x,y,c){f[idx(x,y)]-=c/2;f[idx(-x,-y)]+=c/2}
 function cos(f,x,y,c){f[idx(x,y)]+=c/2;f[idx(-x,-y)]+=c/2}
 sin(fields[0],0,1,a);sin(fields[1],1,0,a);
 cos(fields[2],1,0,1);cos(fields[2],0,1,1);cos(fields[2],1,1,-1);
 // b=(−a² sin x cos y,−a² cos x sin y,0)
 sin(fields[3],1,1,-a*a/2);sin(fields[3],1,-1,-a*a/2);
 sin(fields[4],1,1,-a*a/2);sin(fields[4],-1,1,-a*a/2);
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;
 let ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const rhs=(w,t,o)=>{const aT=a*Math.exp(-nu*t);for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]-.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)))};
 const CT=new Float64Array(M*n),ST=new Float64Array(M*n);for(let j=0;j<M;j++)for(let k=-N;k<=N;k++){let x=2*Math.PI*j*k/M;CT[j*n+k+N]=Math.cos(x);ST[j*n+k+N]=Math.sin(x)}
 function evalGrid(w,im){
 const f=new Float64Array(M*M),fx=new Float64Array(M*M),fy=new Float64Array(M*M);let ar=new Float64Array(n),ai=new Float64Array(n),dr=new Float64Array(n),di=new Float64Array(n);
 for(let ix=0;ix<M;ix++){
 ar.fill(0);ai.fill(0);dr.fill(0);di.fill(0);
 for(let x=-N;x<=N;x++){let c=CT[ix*n+x+N],s=ST[ix*n+x+N];for(let y=-N;y<=N;y++){let v=w[idx(x,y)],yy=y+N;if(im){ar[yy]-=v*s;ai[yy]+=v*c;dr[yy]-=x*v*c;di[yy]-=x*v*s}else{ar[yy]+=v*c;ai[yy]+=v*s;dr[yy]-=x*v*s;di[yy]+=x*v*c}}}
 for(let iy=0;iy<M;iy++){let v=0,d=0,e=0;for(let y=-N;y<=N;y++){let yy=y+N,c=CT[iy*n+yy],s=ST[iy*n+yy];v+=ar[yy]*c-ai[yy]*s;d+=dr[yy]*c-di[yy]*s;e-=y*(ar[yy]*s+ai[yy]*c)}let j=ix*M+iy;f[j]=v;fx[j]=d;fy[j]=e}
 }
 return [f,fx,fy]
 }
 const obs=(t)=>{const grids=fields.map((w,i)=>evalGrid(w,imag[i]));let F=0,A=0,B=0,E=0,D=0,tail=0;for(let q=0;q<5;q++)for(let[x,y,i]of ks)if(Math.max(Math.abs(x),Math.abs(y))>=N-1)tail+=fields[q][i]**2;
 for(let j=0;j<M*M;j++){let z=[grids[0][0][j],grids[1][0][j],grids[2][0][j]],g=[grids[3][0][j],grids[4][0][j],0];let zz=z[0]**2+z[1]**2+z[2]**2,zg=z[0]*g[0]+z[1]*g[1];F+=zz*zg;E+=zz/2;
 for(let k=1;k<=2;k++){let d=[grids[0][k][j],grids[1][k][j],grids[2][k][j]],c=[grids[3][k][j],grids[4][k][j],0];let dd=d[0]**2+d[1]**2+d[2]**2,zd=z[0]*d[0]+z[1]*d[1]+z[2]*d[2],dg=d[0]*g[0]+d[1]*g[1],dc=d[0]*c[0]+d[1]*c[1],zc=z[0]*c[0]+z[1]*c[1];A+=2*dd*zg+4*zd*dg;B+=2*(zz*dc+2*zd*zc);D+=dd}}
 let scale=1/(M*M);return {t,F:F*scale,A:A*scale,B:B*scale,E:E*scale,D:D*scale,tail}}
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz),rows=[];
 for(let step=0;step<=Math.round(T/dt);step++){let t=step*dt;if(step===0||step===Math.round(T/dt))rows.push(obs(t));if(step===Math.round(T/dt))break;for(let w of fields){rhs(w,t,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,t+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,t+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,t+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6}}
 let aint=0,bint=0,dint=0,maxDef=0,maxEDef=0;for(let i=0;i<rows.length-1;i++){let p=rows[i],q=rows[i+1],d=q.t-p.t;aint-=nu*d*(p.A+q.A)/2;bint-=nu*d*(p.B+q.B)/2;dint+=nu*d*(p.D+q.D)/2;maxDef=Math.max(maxDef,Math.abs(aint+bint-(q.F-rows[0].F)));maxEDef=Math.max(maxEDef,Math.abs(dint-(rows[0].E-q.E)))}
 return {N,dt,T,F0:rows[0].F,FT:rows.at(-1).F,Jstar:rows.at(-1).F-rows[0].F,JfromA:aint,JfromB:bint,maxDef,passiveVariance:rows[0].E-rows.at(-1).E,dint,maxEDef,maxTail:Math.max(...rows.map(r=>r.tail)),rows,fields:fields.map(w=>Array.from(w))}
}

function multiGram(N,dt,T=1,nu=.02){
 const n=2*N+1,sz=n*n,M=8*N+1,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 let r=passiveTerminal(N,dt,T,nu),uT=r.fields.slice(0,3).map(a=>Float64Array.from(a));
 let u0=Array.from({length:3},()=>new Float64Array(sz)),b0=Array.from({length:2},()=>new Float64Array(sz));const sin=(w,x,y,c)=>{w[idx(x,y)]-=c/2;w[idx(-x,-y)]+=c/2};const cos=(w,x,y,c)=>{w[idx(x,y)]+=c/2;w[idx(-x,-y)]+=c/2};
 sin(u0[0],0,1,1);sin(u0[1],1,0,1);cos(u0[2],1,0,1);cos(u0[2],0,1,1);cos(u0[2],1,1,-1);sin(b0[0],1,1,-.5);sin(b0[0],1,-1,-.5);sin(b0[1],1,1,-.5);sin(b0[1],-1,1,-.5);
 const ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;
 const CT=new Float64Array(M*n),ST=new Float64Array(M*n);for(let j=0;j<M;j++)for(let k=-N;k<=N;k++){let x=2*Math.PI*j*k/M;CT[j*n+k+N]=Math.cos(x);ST[j*n+k+N]=Math.sin(x)}
 function evalGrid(w,im){
 const f=new Float64Array(M*M);let ar=new Float64Array(n),ai=new Float64Array(n);
 for(let ix=0;ix<M;ix++){
 ar.fill(0);ai.fill(0);for(let x=-N;x<=N;x++){let c=CT[ix*n+x+N],s=ST[ix*n+x+N];for(let y=-N;y<=N;y++){let v=w[idx(x,y)],yy=y+N;if(im){ar[yy]-=v*s;ai[yy]+=v*c}else{ar[yy]+=v*c;ai[yy]+=v*s}}}
 for(let iy=0;iy<M;iy++){let v=0;for(let y=-N;y<=N;y++){let yy=y+N,c=CT[iy*n+yy],s=ST[iy*n+yy];v+=ar[yy]*c-ai[yy]*s}f[ix*M+iy]=v}
 }return f}
 function toImag(f){let re=new Float64Array(n*M),im=new Float64Array(n*M);for(let x=-N;x<=N;x++)for(let iy=0;iy<M;iy++){let a=0,b=0;for(let ix=0;ix<M;ix++){let v=f[ix*M+iy];a+=v*CT[ix*n+x+N];b-=v*ST[ix*n+x+N]}let k=(x+N)*M+iy;re[k]=a;im[k]=b}
 let out=new Float64Array(sz);for(let[x,y,i]of ks){let v=0;for(let iy=0;iy<M;iy++){let k=(x+N)*M+iy;v+=im[k]*CT[iy*n+y+N]-re[k]*ST[iy*n+y+N]}out[i]=v/(M*M)}return out}
 const gridFor=u=>u.map((w,i)=>evalGrid(w,i<2));
 const Gt=gridFor(uT),G0=gridFor(u0);
 function qGrid(grid,p,Mdiag){let h=[new Float64Array(M*M),new Float64Array(M*M)];for(let j=0;j<M*M;j++){let v=grid.map(g=>g[j]),sq=v.reduce((s,x,i)=>s+Mdiag[i]*x*x,0),fac=sq**((p-2)/2);for(let i=0;i<2;i++)h[i][j]=fac*Mdiag[i]*v[i]}return h.map(toImag)}
 function back(a){const rhs=(w,s,o)=>{const aT=Math.exp(-nu*(T-s));for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]+.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)))};
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz);
 for(let step=0;step<Math.round(T/dt);step++){let s=step*dt;for(let w of a){rhs(w,s,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,s+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,s+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,s+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;}}return a}
 function grad(a){let out=new Float64Array(sz);for(let[x,y,i]of ks){let k2=x*x+y*y;if(k2)out[i]=(x*a[0][i]+y*a[1][i])/Math.sqrt(k2)}return out}
 const specs=[["p4",4,[1,1,1]],["p4-x",4,[1.5,1,1]],["p4-y",4,[1,1.5,1]],["p4-z",4,[1,1,1.5]],["p6",6,[1,1,1]],["p8",8,[1,1,1]],["p6-z",6,[1,1,1.5]]];
 let tests=[],names=[];for(let [name,p,diag]of specs){let v=back(qGrid(Gt,p,diag));tests.push(grad(v));names.push(name);if(name==="p4"){let q=qGrid(G0,4,[1,1,1]);let h=q.map((f,i)=>f.map((x,j)=>x-v[i][j]));tests.push(grad(h));names.push("relative-p4")}}
 let b=grad(b0),dot=(a,b)=>{let s=0;for(let i=0;i<sz;i++)s+=a[i]*b[i];return s},p=dot(b,b);
 let basis=[],proj=0,steps=[];for(let i=0;i<tests.length;i++){let q=tests[i].slice(),base=dot(q,q);for(let pass=0;pass<2;pass++)for(let v of basis){let s=dot(q,v);for(let j=0;j<sz;j++)q[j]-=s*v[j];}let s=dot(q,q);if(s>base*1e-14){for(let j=0;j<sz;j++)q[j]/=Math.sqrt(s);basis.push(q);proj+=dot(q,b)**2;}
 steps.push({name:names[i],rank:basis.length,work:-dot(b,tests[i]),testNorm:base,independentNorm:s,minAction:proj,fraction:proj/p})}
 return {N,dt,T,p,steps}
}

function exhaustiveGram(N,dt,T=1,nu=.02){
 const n=2*N+1,sz=n*n,M=8*N+1,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 let r=passiveTerminal(N,dt,T,nu),uT=r.fields.slice(0,3).map(a=>Float64Array.from(a));
 let u0=Array.from({length:3},()=>new Float64Array(sz)),b0=Array.from({length:2},()=>new Float64Array(sz));const sin=(w,x,y,c)=>{w[idx(x,y)]-=c/2;w[idx(-x,-y)]+=c/2};const cos=(w,x,y,c)=>{w[idx(x,y)]+=c/2;w[idx(-x,-y)]+=c/2};
 sin(u0[0],0,1,1);sin(u0[1],1,0,1);cos(u0[2],1,0,1);cos(u0[2],0,1,1);cos(u0[2],1,1,-1);sin(b0[0],1,1,-.5);sin(b0[0],1,-1,-.5);sin(b0[1],1,1,-.5);sin(b0[1],-1,1,-.5);
 const ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;
 const CT=new Float64Array(M*n),ST=new Float64Array(M*n);for(let j=0;j<M;j++)for(let k=-N;k<=N;k++){let x=2*Math.PI*j*k/M;CT[j*n+k+N]=Math.cos(x);ST[j*n+k+N]=Math.sin(x)}
 function evalGrid(w,im){
 const f=new Float64Array(M*M);let ar=new Float64Array(n),ai=new Float64Array(n);
 for(let ix=0;ix<M;ix++){
 ar.fill(0);ai.fill(0);for(let x=-N;x<=N;x++){let c=CT[ix*n+x+N],s=ST[ix*n+x+N];for(let y=-N;y<=N;y++){let v=w[idx(x,y)],yy=y+N;if(im){ar[yy]-=v*s;ai[yy]+=v*c}else{ar[yy]+=v*c;ai[yy]+=v*s}}}
 for(let iy=0;iy<M;iy++){let v=0;for(let y=-N;y<=N;y++){let yy=y+N,c=CT[iy*n+yy],s=ST[iy*n+yy];v+=ar[yy]*c-ai[yy]*s}f[ix*M+iy]=v}
 }return f}
 function toImag(f){let re=new Float64Array(n*M),im=new Float64Array(n*M);for(let x=-N;x<=N;x++)for(let iy=0;iy<M;iy++){let a=0,b=0;for(let ix=0;ix<M;ix++){let v=f[ix*M+iy];a+=v*CT[ix*n+x+N];b-=v*ST[ix*n+x+N]}let k=(x+N)*M+iy;re[k]=a;im[k]=b}
 let out=new Float64Array(sz);for(let[x,y,i]of ks){let v=0;for(let iy=0;iy<M;iy++){let k=(x+N)*M+iy;v+=im[k]*CT[iy*n+y+N]-re[k]*ST[iy*n+y+N]}out[i]=v/(M*M)}return out}
 const gridFor=u=>u.map((w,i)=>evalGrid(w,i<2));
 const Gt=gridFor(uT),G0=gridFor(u0);
 function qGrid(grid,p,Mdiag){let h=[new Float64Array(M*M),new Float64Array(M*M)];for(let j=0;j<M*M;j++){let v=grid.map(g=>g[j]),sq=v.reduce((s,x,i)=>s+Mdiag[i]*x*x,0),fac=sq**((p-2)/2);for(let i=0;i<2;i++)h[i][j]=fac*Mdiag[i]*v[i]}return h.map(toImag)}
 function back(a){const rhs=(w,s,o)=>{const aT=Math.exp(-nu*(T-s));for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]+.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)))};
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz);
 for(let step=0;step<Math.round(T/dt);step++){let s=step*dt;for(let w of a){rhs(w,s,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,s+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,s+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,s+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;}}return a}
 function grad(a){let out=new Float64Array(sz);for(let[x,y,i]of ks){let k2=x*x+y*y;if(k2)out[i]=(x*a[0][i]+y*a[1][i])/Math.sqrt(k2)}return out}
 const specs=[["p4",4,[1,1,1]]];for(let p of [4,6,8])for(let c=0;c<=p;c+=2)for(let a=0;a<=p-c;a++){let b=p-c-a;if(a+b===0)continue;specs.push(["m"+p+"_"+a+"_"+b+"_"+c,p,[a,b,c],"monomial"]);}
function monoGrid(grid,ex){let h=[new Float64Array(M*M),new Float64Array(M*M)];for(let j=0;j<M*M;j++)for(let d=0;d<2;d++){if(!ex[d])continue;let v=ex[d];for(let k=0;k<3;k++)v*=grid[k][j]**(ex[k]-(k===d?1:0));h[d][j]=v}return h.map(toImag)}
 let tests=[],names=[];for(let [name,p,diag,kind]of specs){let v=back(kind==="monomial"?monoGrid(Gt,diag):qGrid(Gt,p,diag));tests.push(grad(v));names.push(name);if(name==="p4"){let q=qGrid(G0,4,[1,1,1]);let h=q.map((f,i)=>f.map((x,j)=>x-v[i][j]));tests.push(grad(h));names.push("relative-p4")}}
 let b=grad(b0),dot=(a,b)=>{let s=0;for(let i=0;i<sz;i++)s+=a[i]*b[i];return s},p=dot(b,b);
 let basis=[],proj=0,steps=[];for(let i=0;i<tests.length;i++){let q=tests[i].slice(),base=dot(q,q);for(let pass=0;pass<2;pass++)for(let v of basis){let s=dot(q,v);for(let j=0;j<sz;j++)q[j]-=s*v[j];}let s=dot(q,q);if(s>base*1e-14){for(let j=0;j<sz;j++)q[j]/=Math.sqrt(s);basis.push(q);proj+=dot(q,b)**2;}
 steps.push({name:names[i],rank:basis.length,work:-dot(b,tests[i]),testNorm:base,independentNorm:s,minAction:proj,fraction:proj/p})}
 return {N,dt,T,p,steps}
}
const mode=process.argv[2]||'small';console.log(JSON.stringify([[8,.005],[12,.0025]].map(([n,d])=>(mode==='full'?exhaustiveGram:multiGram)(n,d)),null,2));
