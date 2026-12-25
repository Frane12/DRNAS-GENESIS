// Exact Gaussian integer convolution and rational output numerators at selected k.
const modes=[[[1,0,1],[0,1,0],[0,0,0]],[[0,1,0],[1,0,0],[0,0,0]],[[1,1,1],[0,0,0],[1,-3,2]],[[0,0,1],[1,0,0],[0,0,0]]];
const v=new Map();for(let [k,r,i] of modes){if(k.reduce((s,x,j)=>s+x*r[j],0)||k.reduce((s,x,j)=>s+x*i[j],0))throw Error("div");v.set(k.join(","),r.map((x,j)=>[x,i[j]]));v.set(k.map(x=>-x).join(","),r.map((x,j)=>[x,-i[j]]))}
const B=new Map(),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],m=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
for(let [ps,a] of v)for(let [qs,b] of v){let p=ps.split(",").map(Number),q=qs.split(",").map(Number),k=p.map((x,j)=>x+q[j]),key=k.join(","),dot=a.reduce((s,z,j)=>add(s,[z[0]*q[j],z[1]*q[j]]),[0,0]);let c=b.map(z=>m(z,[-dot[1],dot[0]]));B.set(key,(B.get(key)??[[0,0],[0,0],[0,0]]).map((z,j)=>add(z,c[j])))}
const k0=[1,1,1],k=k0.join(","),b=B.get(k),vv=v.get(k),n=3,dot=b.reduce((s,z,j)=>add(s,[z[0]*k0[j],z[1]*k0[j]]),[0,0]),ng=k0.map(x=>[-x*dot[0],-x*dot[1]]),nw=ng.map((z,j)=>[-z[0]-n*b[j][0],-z[1]-n*b[j][1]]),ip=z=>vv.reduce((s,a,j)=>s+(j===0?2:1)*(a[0]*z[j][0]+a[1]*z[j][1]),0)*2;
const out={B:b,g_numer:ng,W_numer:nw,denominator:n,pressure_numer:-2*ip(ng),transport:-2*ip(b),joint_numer:2*ip(nw),visc:-2*n*ip(vv),storage:ip(vv)};
if(out.pressure_numer!==8||out.transport!==4||out.joint_numer!==20||out.visc!==-180||out.storage!==30)throw Error("signs");
console.log(JSON.stringify(out));