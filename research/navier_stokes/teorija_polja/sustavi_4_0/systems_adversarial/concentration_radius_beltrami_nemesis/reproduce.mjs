
const nu=.07,A0=2.2,pi=Math.PI,rt=Math.SQRT2,k=[1,1,0],l=[0,1,1],e=[0,0,1],h=[1/rt,-1/rt,0],f=[1,0,0],g=[0,1/rt,-1/rt];
const delta=Math.atan2(-rt,-.5),sigma=pi,active=[(sigma+delta)/2,0,(sigma-delta)/2];
function field(x,t){
 let a=A0*Math.exp(-2*nu*t),al=k.reduce((s,v,i)=>s+v*x[i],0),be=l.reduce((s,v,i)=>s+v*x[i],0);
 let u=e.map((v,i)=>a*(v*Math.cos(al)-h[i]*Math.sin(al))),v=f.map((v,i)=>a*(v*Math.cos(be)-g[i]*Math.sin(be)));
 let du=e.map((v,i)=>-a*(v*Math.sin(al)+h[i]*Math.cos(al))),dv=f.map((v,i)=>-a*(v*Math.sin(be)+g[i]*Math.cos(be)));
 let U=u.map((x,i)=>x+v[i]),B=u.map((_,i)=>k.map((z,j)=>z*du[i]+l[j]*dv[i])),C=u.map((_,i)=>k.map((_,j)=>k.map((_,n)=>-(u[i]*k[j]*k[n]+v[i]*l[j]*l[n]))));
 let G=0,der=[0,0,0],GG=0,str=0,pressure=0,trace=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 G+=B[i][j]**2; trace+=B[i][j]*B[j][i];
 for(let n=0;n<3;n++){
 der[n]+=2*B[i][j]*C[i][j][n];GG+=C[i][j][n]**2;
 str-=2*B[i][j]*B[i][n]*B[n][j];
 pressure+=2*B[i][j]*(B[n][i]*B[n][j]+U[n]*C[n][i][j]);
 }}
 let adv=-U.reduce((s,v,i)=>s+v*der[i],0),lap=nu*(2*GG-4*G),diss=-2*nu*GG;
 return {G,adv,str,pressure,lap,diss,trace,res:adv+str+pressure+lap+diss+4*nu*G}
}
function records(N,t,eps){
const dx=2*pi/N,pts=[];
let a=A0*Math.exp(-2*nu*t);
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let m=0;m<N;m++){
 let y=[i*dx,j*dx,m*dx],x=y.map((v,q)=>v+active[q]);let s=y.reduce((a,v)=>a+2-2*Math.cos(v),0);let vals=field(x,t);
 pts.push([s,vals]);
}
function integ(r,components=false){
 let F=0,Dr=0,parts=[0,0,0,0,0],min=Infinity,max=0,res=0; 
 for(let [s,v] of pts){let b=1+s/r/r,w=b**(-1.25),rw=w*(1+2.5*s/(r*r+s));F+=w*v.G;Dr+=rw*v.G; if(components){for(let [n,key] of ['adv','str','pressure','lap','diss'].entries())parts[n]+=w*v[key];res=Math.max(res,Math.abs(v.res));}}
 let scale=r*dx**3/nu**2;return {F:F*scale,rDr:Dr*scale,parts:parts.map(v=>v*scale),res}
}
let L=0,R=1;while(integ(R).F<eps**2)R*=2;for(let i=0;i<45;i++){let M=(L+R)/2;if(integ(M).F>eps**2)R=M;else L=M}let r=(R+L)/2,v=integ(r,true);
let diff=v.parts.reduce((a,b)=>a+b,0),expected=-4*nu*v.F;
return {N,t,eps,r,active,F:v.F,rDr:v.rDr,dlogr_dt:-expected/v.rDr,parts:v.parts,componentResidual:diff-expected,pointwisePDEResidual:v.res};
}

function fast(N,t,eps){
const nu=.07,a=2.2*Math.exp(-2*nu*t),dx=2*Math.PI/N,N2=N*N,N3=N2*N;
let cos=Array.from({length:N},(_,i)=>Math.cos(i*dx)),S=new Float64Array(N3),G=new Float64Array(N3),L=new Float64Array(N3),D=new Float64Array(N3);
let p=0;for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++){
 let cm=cos[(i-k+N)%N],cp=cos[(i+2*j+k)%N],density=a*a*(4+1.5*cm+.5*cp),lap=a*a*(-3*cm-3*cp);S[p]=6-2*(cos[i]+cos[j]+cos[k]);G[p]=density;L[p]=nu*lap;D[p]=-nu*(lap+4*density);p++;
}
function integ(r,all=false){let F=0,Dr=0,l=0,d=0;for(let i=0;i<N3;i++){let b=1+S[i]/r/r,w=b**(-1.25);F+=w*G[i];if(all){Dr+=w*(1+2.5*S[i]/(r*r+S[i]))*G[i];l+=w*L[i];d+=w*D[i]}}
let c=r*dx**3/nu**2;return [F*c,Dr*c,l*c,d*c]}
let lo=0,hi=.6; while(integ(hi)[0]<eps**2)hi*=2;for(let j=0;j<35;j++){let m=(lo+hi)/2;if(integ(m)[0]<eps**2)lo=m;else hi=m}let r=(lo+hi)/2,[F,rDr,lap,diss]=integ(r,true);return {N,t,eps,r,F,rDr,dlogr_dt:.28*F/rDr,lap,diss};
}
console.log(JSON.stringify({grid:[12,24,48].flatMap(N=>[10,20,40].map(e=>records(N,.4,e))),fine:[10,20,40].map(e=>fast(96,.4,e)),time:[10,20,40].flatMap(e=>[.02,.01,.005].map(dt=>{let l=fast(48,.4-dt,e),r=fast(48,.4+dt,e);return {eps:e,dt,derivative:(Math.log(r.r)-Math.log(l.r))/(2*dt)}}))},null,2));
