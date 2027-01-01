// Node.js, run from this directory: node material_metric_rotation_audit.js
const fs=require('fs'); const trace=JSON.parse(fs.readFileSync(process.argv[2]||'trace_volterra_coefficients.json','utf8')),nu=.02;
const mat=(f)=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>f(i,j)));
const tr=A=>mat((i,j)=>A[j][i]), add=(A,B)=>mat((i,j)=>A[i][j]+B[i][j]), sub=(A,B)=>mat((i,j)=>A[i][j]-B[i][j]), sc=(s,A)=>mat((i,j)=>s*A[i][j]), mul=(A,B)=>mat((i,j)=>A[i].reduce((z,a,k)=>z+a*B[k][j],0)), norm=A=>Math.hypot(...A.flat()), trace3=A=>A[0][0]+A[1][1]+A[2][2];
const axl=W=>[W[2][1],W[0][2],W[1][0]];
const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
const inv=A=>sc(1/det(A),mat((i,j)=>{let r=[0,1,2].filter(x=>x!==j),c=[0,1,2].filter(x=>x!==i);return ((i+j)%2?-1:1)*(A[r[0]][c[0]]*A[r[1]][c[1]]-A[r[0]][c[1]]*A[r[1]][c[0]])}));
const data=trace.map(r=>({t:r.t,labels:r.J.map((J,k)=>{
const A=r.A[k],Jt=tr(J),H=r.H[k],V=r.lapA[k],Jp=mul(A,J),L=mul(Jt,Jp),C=mul(Jt,J),Cp=add(L,tr(L)),W=sub(L,tr(L)),Wp=sc(nu,mul(mul(Jt,sub(V,tr(V))),J)),P=sc(-2,mul(mul(Jt,H),J)),D=sc(nu,mul(mul(Jt,add(V,tr(V))),J)),Q=sc(2,mul(tr(Jp),Jp));
const L_from=sc(.5,add(Cp,W)),Q2=sc(2,mul(mul(tr(L_from),inv(C)),L_from));
const wpull=mul(inv(J),r.w[k].map(a=>[a,0,0])).map(x=>x[0]);
return{C,Cp,W,Wp,P,D,Q,closure:norm(sub(Q,Q2)),axial_error:Math.hypot(...axl(W).map((w,j)=>w-wpull[j])),trace_pressure:trace3(mul(inv(C),sc(-.5,P)))+trace3(mul(A,A)),det:det(J)}
})}));
function integ(end,k,field,weighted,stride=1){ const h=trace[stride].t-trace[0].t,t=trace[end].t;let out=mat(()=>0);for(let j=0;j<=end;j+=stride){let w=j===0||j===end?1:(j/stride)%2===0?2:4;let c=w*h/3*(weighted?t-trace[j].t:1);out=add(out,sc(c,data[j].labels[k][field]));}return out}
let result={numSamples:data.length,numLabels:7,pointwise:{shapeQuadraticIdentity:0,materialVorticityIdentity:0,pressureTrace:0,detDefect:0},controls:{}};
for(const row of data)for(const l of row.labels){let p=result.pointwise;p.shapeQuadraticIdentity=Math.max(p.shapeQuadraticIdentity,l.closure);p.materialVorticityIdentity=Math.max(p.materialVorticityIdentity,l.axial_error);p.pressureTrace=Math.max(p.pressureTrace,Math.abs(l.trace_pressure));p.detDefect=Math.max(p.detDefect,Math.abs(l.det-1))}
for(let stride of [1,2]){let rec={maxW:0,maxC:0,endpointW:0,endpointC:0,center:null};for(let end=2*stride;end<data.length;end+=2*stride)for(let k=0;k<7;k++){let l0=data[0].labels[k],l=data[end].labels[k],dt=data[end].t-trace[0].t;let pw=integ(end,k,'Wp',false,stride),p=integ(end,k,'P',true,stride),d=integ(end,k,'D',true,stride),q=integ(end,k,'Q',true,stride),wh=add(l0.W,pw),ch=add(add(l0.C,sc(dt,l0.Cp)),add(add(p,d),q)),ew=norm(sub(wh,l.W)),ec=norm(sub(ch,l.C));rec.maxW=Math.max(rec.maxW,ew);rec.maxC=Math.max(rec.maxC,ec);if(end===20){rec.endpointW=Math.max(rec.endpointW,ew);rec.endpointC=Math.max(rec.endpointC,ec);if(k===0)rec.center={W_initial:axl(l0.W),W_final:axl(l.W),W_viscosity:axl(pw),W_pred:axl(wh),C_actual:l.C,C_pred:ch,C_pressure:p,C_visc:d,C_motion:q};}}result.controls[stride]=rec}
console.log(JSON.stringify(result,null,2));