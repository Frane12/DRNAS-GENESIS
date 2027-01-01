function globalSnap(N,nu,delta,sgn=-1){
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),mv=(A,v)=>A.map(a=>dot(a,v)),matmul=(A,B)=>A.map(row=>[0,1,2].map(j=>row.reduce((s,x,k)=>s+x*B[k][j],0))),con=(a,M,b)=>dot(a,mv(M,b)),outer=(v,w)=>v.map(x=>w.map(y=>x*y)),zeros=()=>[[0,0,0],[0,0,0],[0,0,0]],eye=()=>[[1,0,0],[0,1,0],[0,0,1]],add=(a,b,c=1)=>a.map((r,i)=>r.map((v,j)=>v+c*b[i][j]));
function eig(M){let A=M.map(r=>r.slice()),V=eye();for(let it=0;it<32;it++){let p=0,q=1;if(Math.abs(A[0][2])>Math.abs(A[p][q])){p=0;q=2;}if(Math.abs(A[1][2])>Math.abs(A[p][q])){p=1;q=2;}let a=A[p][q];if(Math.abs(a)<1e-14)break;let tau=(A[q][q]-A[p][p])/(2*a),t=(tau>=0?1:-1)/(Math.abs(tau)+Math.sqrt(1+tau*tau)),c=1/Math.sqrt(1+t*t),s=t*c;let pp=A[p][p],qq=A[q][q];A[p][p]=pp-t*a;A[q][q]=qq+t*a;A[p][q]=A[q][p]=0;for(let k=0;k<3;k++){if(k!==p&&k!==q){let a1=A[k][p],a2=A[k][q];A[k][p]=A[p][k]=c*a1-s*a2;A[k][q]=A[q][k]=s*a1+c*a2;}let v1=V[k][p],v2=V[k][q];V[k][p]=c*v1-s*v2;V[k][q]=s*v1+c*v2;}}
let inds=[0,1,2].sort((a,b)=>A[a][a]-A[b][b]);return [inds.map(i=>A[i][i]),inds.map(i=>V.map(row=>row[i]))];}
let sum={storage:[0,0,0,0],stretch:[0,0,0,0],visc:[0,0,0,0],Jp:[0,0,0,0],Jr:[0,0,0,0],Jv:[0,0,0,0],mask:[0,0,0,0],rate:[0,0,0,0],P:0,Y:0,W:0,volumePure:0,maskVolume:0,err:0,eigErr:0};
let f=s=>s<=1?[0,0]:s>=2?[1,0]:[(s-1)**2*(5-2*s),6*(s-1)*(2-s)];
for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let d=0;d<N;d++){
 let x=2*Math.PI*a/N,y=2*Math.PI*b/N,z=2*Math.PI*d/N,A=x,B=y+z,C=A+B;
 let g=[[Math.cos(C),-Math.sin(B)+Math.cos(C),-Math.sin(B)+Math.cos(C)+Math.cos(z)],[-Math.sin(A)-Math.cos(C),-Math.sin(B)-Math.cos(C),-Math.sin(B)-Math.cos(C)],[0,Math.sin(B),Math.sin(B)]].map(r=>r.map(v=>sgn*v));
 let lg=[[-3*Math.cos(C),2*Math.sin(B)-3*Math.cos(C),2*Math.sin(B)-3*Math.cos(C)-Math.cos(z)],[Math.sin(A)+3*Math.cos(C),2*Math.sin(B)+3*Math.cos(C),2*Math.sin(B)+3*Math.cos(C)],[0,-2*Math.sin(B),-2*Math.sin(B)]].map(r=>r.map(v=>sgn*v));
 let S=g.map((row,i)=>row.map((v,j)=>(v+g[j][i])/2)),LS=lg.map((r,i)=>r.map((v,j)=>(v+lg[j][i])/2)),w=[g[2][1]-g[1][2],g[0][2]-g[2][0],g[1][0]-g[0][1]],lw=[lg[2][1]-lg[1][2],lg[0][2]-lg[2][0],lg[1][0]-lg[0][1]];
 let H=zeros();for(let [k,p] of [[[1,-1,-1],Math.cos(A-B)/3],[[1,1,1],-Math.cos(C)/3],[[2,1,1],-Math.sin(2*A+B)/6],[[0,1,1],Math.sin(B)/2],[[1,2,2],Math.sin(A+2*B)/9],[[1,0,0],-Math.sin(A)]])H=add(H,outer(k,k),-p);
 let O=g.map((r,i)=>r.map((v,j)=>(v-g[j][i])/2)),OO=matmul(O,O),DS=add(add(add(matmul(S,S),OO),H),LS,-nu).map(r=>r.map(v=>-v));
 let [lam,vectors]=eig(S),wi=vectors.map(v=>dot(v,w)),lwi=vectors.map(v=>dot(v,lw)),ldot=vectors.map(v=>con(v,DS,v)),g1=lam[1]-lam[0],g2=lam[2]-lam[1];
 let [p1,p1d]=f(g1/delta),[p2,p2d]=f(g2/delta),chi=p1*p2,dchi=chi===0?0:p1d*(ldot[1]-ldot[0])*p2/delta+p2d*(ldot[2]-ldot[1])*p1/delta;
 let W=dot(w,w),P=dot(w,mv(S,w)),V=nu*dot(w,lw),Y=P+V,local=[0,0,0,0];
 sum.volumePure+=chi===1?1:0;sum.maskVolume+=chi;sum.P+=P;sum.Y+=Y;sum.W+=W/2;
 for(let i=0;i<3;i++){let en=wi[i]**2/2;sum.storage[i]+=chi*en;sum.stretch[i]+=chi*lam[i]*wi[i]**2;sum.visc[i]+=chi*nu*wi[i]*lwi[i];sum.mask[i]+=dchi*en;local[i]=chi*(lam[i]*wi[i]**2+nu*wi[i]*lwi[i])+dchi*en;
 sum.eigErr=Math.max(sum.eigErr,Math.sqrt(dot(mv(S,vectors[i]).map((v,j)=>v-lam[i]*vectors[i][j]),mv(S,vectors[i]).map((v,j)=>v-lam[i]*vectors[i][j]))));}
 if(chi>0)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){for(let [lab,M,s] of [["Jp",H,-1],["Jr",OO,-1],["Jv",LS,nu]]){let J=-chi*wi[i]*wi[j]*s*con(vectors[i],M,vectors[j])/(lam[j]-lam[i]);sum[lab][i]+=J;sum[lab][j]-=J;local[i]+=J;local[j]-=J;}}
 sum.storage[3]+=(1-chi)*W/2;sum.stretch[3]+=(1-chi)*P;sum.visc[3]+=(1-chi)*V;sum.mask[3]-=dchi*W/2;local[3]=(1-chi)*Y-dchi*W/2;sum.err=Math.max(sum.err,Math.abs(local.reduce((a,b)=>a+b,0)-Y));for(let i=0;i<4;i++)sum.rate[i]+=local[i];
}
for(let k of Object.keys(sum))if(k!=="err"&&k!=="eigErr")sum[k]=Array.isArray(sum[k])?sum[k].map(x=>x/N**3):sum[k]/N**3;return {N,delta,nu,sgn,...sum};}
for(const N of [16,32,64]) for(const delta of [.2,.4]) console.log(JSON.stringify(globalSnap(N,.01,delta,-1)));