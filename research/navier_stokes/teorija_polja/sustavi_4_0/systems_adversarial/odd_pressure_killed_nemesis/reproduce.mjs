
function run(N,dt,K=1.5,Lambda=3,ell=0.8){
let A=2.2,nu=.07,T=1,h=2*Math.PI/N,N2=N*N,steps=Math.round(T/dt),start=steps/4;
let sn=Array.from({length:N},(_,i)=>Math.sin(i*h)),cs=Array.from({length:N},(_,i)=>Math.cos(i*h)),xp=id=>Math.floor(id/N),yp=id=>id%N;
let mean=x=>x.reduce((a,b)=>a+b,0)/N2,vec=()=>new Float64Array(N2),add=(x,v,c)=>x.map((a,i)=>a+c*v[i]);
let g=(t,rec)=>{let a=A*Math.exp(-nu*t),out=vec();if(rec)for(let i=0;i<N2;i++)out[i]=a*a*(cs[xp(i)]+cs[yp(i)])**2;return out};
function fields(t){let a=A*Math.exp(-nu*t),F=vec(),V=vec(),P=vec(),D=vec();for(let i=0;i<N2;i++){
let x=xp(i),y=yp(i),ux=a*sn[y],uy=a*sn[x],r=Math.hypot(ux,uy);
V[i]=Lambda*Math.max(0,1-r*r/K/K)**2;
if(r>K){let f=1-3*K*K/r/r+2*K**3/r**3,f2=6*K*K*(r-K)/r**4;
F[i]=(r-K)**3/(r*r); P[i]=f/r*(ux*a*a*sn[x]*cs[y]+uy*a*a*sn[y]*cs[x]);
let grx=uy/r*a*cs[x],gry=ux/r*a*cs[y],gr2=grx*grx+gry*gry;
D[i]=nu*(f2*gr2+f/r*(a*a*(cs[x]**2+cs[y]**2)-gr2));}}
return {F,V,P,D}}
function Aop(t,z,adj,rec){let a=A*Math.exp(-nu*t),f=fields(t),out=g(t,rec);for(let i=0;i<N2;i++){
let x=xp(i),y=yp(i),p=z[((x+1)%N)*N+y],m=z[((x+N-1)%N)*N+y],q=z[x*N+(y+1)%N],n=z[x*N+(y+N-1)%N];
out[i]+=nu*(p+m+q+n-4*z[i])/h/h+(adj?1:-1)*a*(sn[y]*(p-m)+sn[x]*(q-n))/(2*h)-f.V[i]*z[i]
}return out}
function rk(t,z,sgn,adj,rec){let d=sgn*dt; // time backward adjoint PDE derivative -A* -G, evolution step positive elapsed
let k1=Aop(t,z,adj,rec),k2=Aop(t+d/2,add(z,k1,dt/2),adj,rec),k3=Aop(t+d/2,add(z,k2,dt/2),adj,rec),k4=Aop(t+d,add(z,k3,dt),adj,rec);
return z.map((v,i)=>v+dt/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]))}
let Z=vec(),vals=[],min=0;for(let j=steps;j>=0;j--){let t=j*dt,f=fields(t);let dot=v=>mean(v.map((x,i)=>x*Z[i]));let rg=g(t,true),H=mean(rg.map((v,i)=>v*f.F[i]));vals[j]={P:dot(f.P),D:dot(f.D),mass:mean(Z),kill:dot(f.V),G:mean(rg),H,init:dot(f.F)};for(let v of Z) min=Math.min(min,v);if(j)Z=rk(t,Z,-1,true,j>start)}
function sim(key,l,r){let z=vals[l][key]+vals[r][key];for(let j=l+1;j<r;j++)z+=(j%2===0?2:4)*vals[j][key];return z*dt/3}
let H=sim("H",start,steps),P=sim("P",0,steps),D=sim("D",0,steps),G=sim("G",start,steps),kill=sim("kill",0,steps),init=vals[0].init,nearFrac=1-Math.sin(Math.SQRT2*ell)/(Math.SQRT2*ell);
// Independent forward generator: same actual forcing P-D and initial F; receiver integrated with RK4 stage weights for discrete duality check.
function rhs(t,z){let f=fields(t);return Aop(t,z,false,false).map((v,i)=>v+f.P[i]-f.D[i])}
let z=fields(0).F,front=0;function recv(t,z){let r=g(t,true);return mean(r.map((v,i)=>v*z[i]))}
for(let j=0;j<steps;j++){let t=j*dt,k1=rhs(t,z),z2=add(z,k1,dt/2),k2=rhs(t+dt/2,z2),z3=add(z,k2,dt/2),k3=rhs(t+dt/2,z3),z4=add(z,k3,dt),k4=rhs(t+dt,z4);if(j>=start)front+=dt/6*(recv(t,z)+2*recv(t+dt/2,z2)+2*recv(t+dt/2,z3)+recv(t+dt,z4));z=z.map((v,i)=>v+dt/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]))}
let final=fields(T).F,err=Math.sqrt(mean(z.map((v,i)=>(v-final[i])**2)));
return {N,dt,K,Lambda,ell,H,P,D,init,residual:H-init-P+D,near:P*nearFrac,far:P*(1-nearFrac),G,kill,mass0:vals[0].mass,massResidual:G-kill-vals[0].mass,min,forwardReceiver:front,forwardDualResidual:front-init-P+D,forwardFieldL2Error:err};
}

function oddAngle(M,R,x=.63,y=1.11,ell=.8,t=.43,rotation=0){
let a=2.2*Math.exp(-.07*t),d=[0,0,0],c=Math.cos(rotation),s=Math.sin(rotation);
let q=(x,y)=>2*a*a*Math.cos(x)*Math.cos(y);
for(let j=0;j<M;j++){
 let z=1-2*(j+.5)/M,phi=j*Math.PI*(3-Math.sqrt(5)),w=Math.sqrt(1-z*z),xx=w*Math.cos(phi),yy=w*Math.sin(phi),th=[c*xx+s*z,yy,-s*xx+c*z];
 for(let k=0;k<R;k++){
 let r=ell*(k+.5)/R,dd=q(x-r*th[0],y-r*th[1])-q(x+r*th[0],y+r*th[1]);
 for(let i=0;i<3;i++)d[i]+=ell/(2*M*R)*th[i]*dd;
 }}
let f=1-Math.sin(Math.SQRT2*ell)/(Math.SQRT2*ell),ex=[a*a*Math.sin(x)*Math.cos(y)*f,a*a*Math.sin(y)*Math.cos(x)*f,0];
return {M,R,rotation,actual:d,expected:ex,error:Math.hypot(...d.map((v,i)=>v-ex[i]))}
}
console.log(JSON.stringify({grid:[run(24,.005),run(24,.0025),run(48,.0025),run(96,.00125)],angles:[64,256,1024,4096].flatMap(M=>[0,.73].map(rot=>oddAngle(M,64,.63,1.11,.8,.43,rot)))},null,2));
