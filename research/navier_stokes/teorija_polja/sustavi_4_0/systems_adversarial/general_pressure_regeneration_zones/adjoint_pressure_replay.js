
function adjoint(N,dt,T=6,nu=.02,a=1){
 const n=2*N+1,sz=n*n,idx=(x,y)=>(x+N)*n+y+N,valid=(x,y)=>Math.abs(x)<=N&&Math.abs(y)<=N;
 let w=new Float64Array(sz);function sin(x,y,c){w[idx(x,y)]-=c/2;w[idx(-x,-y)]+=c/2}
 sin(1,0,.15);sin(1,1,.05);sin(-1,1,.05);
 const get=(w,x,y)=>valid(x,y)?w[idx(x,y)]:0;
 let ks=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)ks.push([x,y,idx(x,y)]);
 const rhs=(w,s,o)=>{const aT=a*Math.exp(-nu*(T-s));for(let[x,y,i]of ks)o[i]=-nu*(x*x+y*y)*w[i]+.5*aT*(x*(get(w,x,y-1)-get(w,x,y+1))+y*(get(w,x-1,y)-get(w,x+1,y)))};
 const obs=(w,s)=>{let t=T-s,h=a*Math.exp(-nu*t),m=.5;
 let U=[-h*get(w,0,1)/m,-h*get(w,1,0)/m];
 let G=[h*h*(get(w,1,1)+get(w,1,-1))/(2*m),h*h*(get(w,1,1)+get(w,-1,1))/(2*m)];
 let tail=0;for(let[x,y,i]of ks)if(Math.max(Math.abs(x),Math.abs(y))>=N-1)tail+=w[i]*w[i];
 return {t,U,G,Ec:.5*(U[0]*U[0]+U[1]*U[1]),P:(U[0]*G[0]+U[1]*G[1]),tail};
 };
 let k1=new Float64Array(sz),k2=new Float64Array(sz),k3=new Float64Array(sz),k4=new Float64Array(sz),tmp=new Float64Array(sz),rows=[];for(let step=0;step<=Math.round(T/dt);step++){let s=step*dt;if(step%Math.max(1,Math.round(.01/dt))===0)rows.push(obs(w,s));if(step===Math.round(T/dt))break;rhs(w,s,k1);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k1[i]/2;rhs(tmp,s+dt/2,k2);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k2[i]/2;rhs(tmp,s+dt/2,k3);for(let i=0;i<sz;i++)tmp[i]=w[i]+dt*k3[i];rhs(tmp,s+dt,k4);for(let i=0;i<sz;i++)w[i]+=dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6}
 rows.reverse();let sum=0,err=0,signs=[0,0];for(let i=0;i<rows.length-1;i++){let p=rows[i],q=rows[i+1];sum+=(q.t-p.t)*(p.P+q.P)/2;err=Math.max(err,Math.abs(sum-(rows[0].Ec-q.Ec)));if(p.P>0) signs[0]++;else if(p.P<0)signs[1]++;}
 return {N,dt,T,Ec0:rows[0].Ec,EcT:rows.at(-1).Ec,integral:sum,endpoint:rows[0].Ec-rows.at(-1).Ec,maxClosure:err,maxTail:Math.max(...rows.map(r=>r.tail)),signs,rows}
}
const configs=[[12,.005],[16,.005],[16,.0025],[20,.0025]];
console.log(JSON.stringify(configs.map(([n,d])=>adjoint(n,d)),null,2));
