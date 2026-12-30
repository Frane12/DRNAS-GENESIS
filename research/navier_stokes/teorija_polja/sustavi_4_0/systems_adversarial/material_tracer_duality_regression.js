// Manufactured exact periodic NS trajectory, extruded Taylor–Green, ν=0.5.
// Independent finite-volume Heun forward and exact discrete transpose.
// Run: node material_tracer_duality_regression.js
const nu=.5, T=.4, dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0), add=(a,b,c=1)=>a.map((v,i)=>v+c*b[i]), norm=a=>Math.sqrt(dot(a,a));
function trial(n,boost=[0,0,0]){
 const dx=2*Math.PI/n, M=n*n, dtmax=.12*dx*dx/nu;
 const grid=Array.from({length:M},(_,i)=>[(i%n+.5)*dx,(Math.floor(i/n)+.5)*dx]);
 const next=(i,j)=>j===0?(i%n===n-1?i-n+1:i+1):(i+n)%M;
 const times=Array.from({length:Math.ceil(T/dtmax)+1},(_,i)=>i*T/Math.ceil(T/dtmax));
 function state(t){
   const a=Math.exp(-2*nu*t), [bx,by,bz]=boost;
   const val=(x,y)=>{x-=bx*t;y-=by*t;return [a*Math.sin(x)*Math.cos(y)+bx,-a*Math.cos(x)*Math.sin(y)+by,bz]};
   const u=grid.map(([x,y])=>val(x,y));
   const e=u.map(v=>dot(v,v)/2);
   const pgrad=grid.map(([x,y])=>[-a*a*Math.sin(2*(x-bx*t))/2,-a*a*Math.sin(2*(y-by*t))/2,0]);
   const p=u.map((v,i)=>-dot(v,pgrad[i]));
   const d=grid.map(([x,y])=>{x-=bx*t;y-=by*t;return 2*nu*a*a*((Math.cos(x)*Math.cos(y))**2+(Math.sin(x)*Math.sin(y))**2)});
   const face=grid.map(([x,y])=>[val(x+dx/2,y)[0],val(x,y+dx/2)[1]]);
   return {u,e,p,d,face,pgrad};
 }
 // Conservative centered flux; scatter its transpose independently.
 function L(q,f,transpose=false){
   const h=Array(M).fill(0);
   for(let i=0;i<M;i++)for(let j=0;j<2;j++){
     const k=next(i,j),v=f[i][j]/(2*dx),diff=nu/(dx*dx);
     if(!transpose){const flux=v*(q[i]+q[k])-diff*(q[k]-q[i]);h[i]-=flux;h[k]+=flux}
     else{const delta=q[k]-q[i];h[i]+=(v+diff)*delta;h[k]+=(v-diff)*delta}
   }return h;
 }
 let initial=state(0),last=initial,zero=Array(M).fill(0),q=[zero.slice(),zero.slice(),initial.e.slice(),...Array.from({length:3},(_,j)=>initial.u.map(v=>v[j]))], evals=[], maxDual=0;
 function src(s,c){return c===0?s.p:c===1?s.d:zero}
 for(let k=0;k<times.length-1;k++){
   let t=times[k],h=times[k+1]-t,s0=last,s1=state(times[k+1]);last=s1;
   q=q.map((v,c)=>{let k1=add(L(v,s0.face),src(s0,c)),v1=add(v,k1,h),k2=add(L(v1,s1.face),src(s1,c));return add(v,add(k1,k2),h/2)});
   if(k===Math.floor((times.length-2)/2)||k===times.length-2){
     const tb=times[k+1],f=grid.map(([x,y])=>Math.exp(1.3*(Math.cos(x-.46-boost[0]*tb)+Math.cos(y-.83-boost[1]*tb))));
     const m=f.reduce((a,b)=>a+b,0), initV=q.slice(3).map(v=>dot(f,v)), endV=Array.from({length:3},(_,j)=>dot(f,s1.u.map(v=>v[j])));
     const P=dot(f,q[0]),D=dot(f,q[1]),A=dot(f,q[2]),Q=P-(dot(endV,endV)-dot(initV,initV))/(2*m);
     let lambda=f.slice(),pb=0,db=0,cb=0,mp=[0,0,0],md=[0,0,0], maxStepDual=0;
     for(let l=k;l>=0;l--){
       const t0=times[l],t1=times[l+1],h=t1-t0,a=state(t0),b=state(t1);
       const w0=add(lambda,L(lambda,b.face,true),h),w1=lambda;
       pb+=h/2*(dot(w0,a.p)+dot(w1,b.p));db+=h/2*(dot(w0,a.d)+dot(w1,b.d));
       for(let j=0;j<3;j++)mp[j]+=h/2*(dot(w0,a.pgrad.map(v=>-v[j]))+dot(w1,b.pgrad.map(v=>-v[j])));
       const cov=(w,s)=>{let mm=w.reduce((x,y)=>x+y,0);let U=[0,1,2].map(j=>dot(w,s.u.map(v=>v[j]))/mm);return dot(w,s.p)-dot(w,s.pgrad.map(g=>-dot(U,g)))};
       cb+=h/2*(cov(w0,a)+cov(w1,b));
       lambda=add(lambda,add(L(w0,a.face,true),L(w1,b.face,true)),h/2);
     }
     let ab=dot(lambda,initial.e), vb=[0,1,2].map(j=>dot(lambda,initial.u.map(v=>v[j])));
     maxDual=Math.max(Math.abs(P-pb),Math.abs(D-db),Math.abs(A-ab),...initV.map((v,j)=>Math.abs(v-vb[j])))/m;
     evals.push({t:tb,Q:Q/m,P:P/m,D:D/m,dual:maxDual,energyDef:(dot(f,s1.e)-A+D-P)/m,momentumDef:norm(endV.map((v,j)=>v-initV[j]-mp[j]))/m,centeredStageDef:(Q-cb)/m});
   }
 }
 return evals;
}
for(const n of [8,16,32,64]){
 const a=trial(n),b=trial(n,[.2,-.15,.1]); 
 console.log(JSON.stringify({n,base:a,boost:b,galilean:a.map((x,j)=>Math.abs(x.Q-b[j].Q))}));
}
