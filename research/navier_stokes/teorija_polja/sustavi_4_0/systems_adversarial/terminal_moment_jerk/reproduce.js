
function jerkMoments(N,dt,T=2,nu=.02){
 const n=2*N+1,sz=n*n,M=8*N+1,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 const sin=(w,x,y,c)=>{w[idx(x,y)]-=c/2;w[idx(-x,-y)]+=c/2};const cos=(w,x,y,c)=>{w[idx(x,y)]+=c/2;w[idx(-x,-y)]+=c/2};
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;const ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const rhs=(w,t,o)=>{const aT=Math.exp(-nu*t);for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]-.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)))};
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz);
 function step(w,t){rhs(w,t,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,t+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,t+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,t+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;}
 const CT=new Float64Array(M*n),ST=new Float64Array(M*n);for(let j=0;j<M;j++)for(let k=-N;k<=N;k++){let x=2*Math.PI*j*k/M;CT[j*n+k+N]=Math.cos(x);ST[j*n+k+N]=Math.sin(x)}
 function evalGrid(w,im){
 const f=new Float64Array(M*M);let ar=new Float64Array(n),ai=new Float64Array(n);
 for(let ix=0;ix<M;ix++){
 ar.fill(0);ai.fill(0);for(let x=-N;x<=N;x++){let c=CT[ix*n+x+N],s=ST[ix*n+x+N];for(let y=-N;y<=N;y++){let v=w[idx(x,y)],yy=y+N;if(im){ar[yy]-=v*s;ai[yy]+=v*c}else{ar[yy]+=v*c;ai[yy]+=v*s}}}
 for(let iy=0;iy<M;iy++){let v=0;for(let y=-N;y<=N;y++){let yy=y+N,c=CT[iy*n+yy],s=ST[iy*n+yy];v+=ar[yy]*c-ai[yy]*s}f[ix*M+iy]=v}
 }return f}
 let times=[0,.05,.1,.25,.5,.75,.99,1,1.01,1.25,1.5,1.75,2], wanted=new Set(times.map(t=>Math.round(t/dt))),w=new Float64Array(sz);cos(w,1,0,3);
 let rows=[];
 function obs(source,w){
 let t=source*dt,A=Math.exp(-nu*t),z0=A*A/2;for(let[x,y,i]of ks)z0+=.5*(x*x+y*y)*w[i]*w[i];
 let f=Array.from({length:7},()=>new Float64Array(sz));sin(f[0],0,1,A);sin(f[1],1,0,A);f[2]=w.slice();sin(f[3],1,1,-A*A/2);sin(f[3],1,-1,-A*A/2);sin(f[4],1,1,-A*A/2);sin(f[4],-1,1,-A*A/2);
 // h=(D_t-nu Delta)b = u_h·grad b, since b is a pure heat eigenmode.
 let a3=A**3;sin(f[5],0,1,.5*a3);sin(f[5],2,1,-.25*a3);sin(f[5],-2,1,-.25*a3);sin(f[5],1,2,-.25*a3);sin(f[5],-1,2,-.25*a3);
 sin(f[6],1,0,.5*a3);sin(f[6],1,2,-.25*a3);sin(f[6],1,-2,-.25*a3);sin(f[6],2,1,-.25*a3);sin(f[6],2,-1,-.25*a3);
 for(let k=source;k<Math.round(T/dt);k++)for(let v of f)step(v,k*dt);
 let grids=f.map((a,i)=>evalGrid(a,i!==2));let out={t,Z:z0};
 for(let p of [3,4,6,8]){let C=0,Cp=0,H=0,J=0;for(let j=0;j<M*M;j++){let v=[grids[0][j],grids[1][j],grids[2][j]],g=[grids[3][j],grids[4][j]],h=[grids[5][j],grids[6][j]],q=v[0]**2+v[1]**2+v[2]**2,sq=Math.sqrt(q),vg=v[0]*g[0]+v[1]*g[1],vh=v[0]*h[0]+v[1]*h[1],gg=g[0]**2+g[1]**2;C+=sq**p/p;Cp-=sq**(p-2)*vg;H+=sq**(p-2)*gg+(q>0?(p-2)*sq**(p-4)*vg*vg:0);J-=sq**(p-2)*vh}
 let norm=M*M;C/=norm;Cp/=norm;H/=norm;J/=norm;out["p"+p]={C,Cp,Cpp:H+J,positive:H,jerk:J,rootSquare:H-(p-1)/p*Cp*Cp/C}}
 return out;
 }
 for(let k=0;k<=Math.round(T/dt);k++){if(wanted.has(k))rows.push(obs(k,w));if(k===Math.round(T/dt))break;step(w,k*dt)}
 let mid=rows.find(x=>x.t===1),left=rows.find(x=>Math.abs(x.t-.99)<1e-8),right=rows.find(x=>Math.abs(x.t-1.01)<1e-8);let diff={};for(let p of [3,4,6,8]){let k="p"+p;diff[k]={CpFD:(right[k].C-left[k].C)/.02,Cp:mid[k].Cp,CppFD:(right[k].Cp-left[k].Cp)/.02,Cpp:mid[k].Cpp}}
 return{N,dt,T,rows,diff}
}
console.log(JSON.stringify([[8,.005],[12,.0025]].map(([n,d])=>jerkMoments(n,d)),null,2));
