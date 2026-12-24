// Exact weighted helical triad identities; not a fluid trajectory.
function triadAudit(){
const C=x=>[BigInt(x),0n],ca=(a,b)=>[a[0]+b[0],a[1]+b[1]],cm=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cs=(a,s)=>[a[0]*BigInt(s),a[1]*BigInt(s)],cv=(a,b)=>a.map((v,i)=>ca(v,b[i])),vs=(a,s)=>a.map(x=>cs(x,s)),cd=(a,b)=>a.reduce((s,v,i)=>ca(s,cm(v,b[i])),[0n,0n]),cx=(a,b)=>a.map((_,i)=>ca(cm(a[(i+1)%3],b[(i+2)%3]),cs(cm(a[(i+2)%3],b[(i+1)%3]),-1))),rd=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n),rc=(a,b)=>a.map((_,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],vzero=[[0n,0n],[0n,0n],[0n,0n]];
let tests=0,nonzero=0;
for(const triad of [[[3,0,0,3],[0,4,0,4],[-3,-4,0,5]],[[0,6,0,6],[0,0,8,8],[0,-6,-8,10]],[[5,0,0,5],[0,0,12,12],[-5,0,-12,13]]]){
let k=triad.map(x=>x.slice(0,3).map(BigInt)),rad=triad.map(x=>BigInt(x[3]));for(const s of [-1n,1n])for(const t of [-1n,1n])for(const u of [-1n,1n]){
let lam=[s*rad[0],t*rad[1],u*rad[2]],sign=[s,t,u],v=k.map((x,i)=>rc(x,[2n,3n,7n]));let U=k.map((x,i)=>v[i].map((z,j)=>[rad[i]*z,sign[i]*rc(x,v[i])[j]]));
const delta=cd(U[0],cx(U[1],U[2]));
for(const h of [[1n,1n,1n],lam,rad.map(v=>v*v),[2n,7n,11n],[-3n,4n,8n]]){
let lamb=[0n,0n],conv=[0n,0n],expected=cs(delta,h[0]*(lam[2]-lam[1])+h[1]*(lam[0]-lam[2])+h[2]*(lam[1]-lam[0]));
for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;let kp=k[j].map(C),kl=k[l].map(C);
let lpair=cv(vs(cx(U[j],U[l]),lam[l]),vs(cx(U[l],U[j]),lam[j]));
lamb=ca(lamb,cs(cd(U[i],lpair),h[i]));
let cpair=cv(U[l].map(z=>cm(cd(U[j],kl),z)),U[j].map(z=>cm(cd(U[l],kp),z))).map(z=>cm([0n,-1n],z));
conv=ca(conv,cs(cd(U[i],cpair),h[i]));}
if(!eq(lamb,expected)||!eq(conv,expected))throw Error("triad polynomial mismatch");
if(h===lam||h.every(x=>x===1n)){if(!eq(expected,[0n,0n]))throw Error("invariant cancellation");}
if(!eq(expected,[0n,0n]))nonzero++;
tests++;}
}
}
return {weighted_3d_helical_triad_tests:tests,nonzero_weighted_transfers:nonzero,status:"PASS"};
}
console.log(JSON.stringify(triadAudit(),null,2));
