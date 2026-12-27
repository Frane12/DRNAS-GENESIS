function localAudit(){
const key=k=>k.join(","),parse=s=>s.split(",").map(Number),k2=k=>k.reduce((a,b)=>a+b*b,0);
const cadd=(a,b)=>[a[0]+b[0],a[1]+b[1]],cmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],scale=(a,b)=>[a[0]*b,a[1]*b];
const zero=[0n,0n],iMul=(a,k)=>[-a[1]*BigInt(k),a[0]*BigInt(k)];
const add=(m,k,v)=>{k=key(k);let old=m.get(k)||zero;m.set(k,cadd(old,v))}, lin=(a,b,sgn=1n)=>{let o=new Map(a);for(let [k,v]of b)add(o,parse(k),scale(v,sgn));return o}, sc=(a,s)=>new Map([...a].map(([k,v])=>[k,scale(v,s)])), der=(a,j)=>new Map([...a].map(([k,v])=>[k,iMul(v,parse(k)[j])])),L=a=>new Map([...a].map(([k,v])=>[k,scale(v,BigInt(k2(parse(k))))]));
function mul(a,b){let o=new Map;for(let [ka,va]of a)for(let[kb,vb]of b){let x=parse(ka),y=parse(kb);add(o,x.map((z,i)=>z+y[i]),cmul(va,vb))}return o}
let U=[new Map,new Map,new Map];for(let ax of [1,2])for(let m of [-1,0,1])for(let s of [-1,1]){let k=[m,0,0];k[ax]=s;let v=m===0?[[16,0],[0,0],[0,0]]:[[-4,4*m],[0,0],[0,0]];v[ax]=[-m*s*v[0][0],-m*s*v[0][1]];for(let j=0;j<3;j++)add(U[j],k,v[j].map(BigInt))}
for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1]){let k=[m,i,j],v=[[0,2*m],[0,-i],[0,-j]];for(let j=0;j<3;j++)add(U[j],k,v[j].map(BigInt))}
let W=U.map(L),G=U.map(a=>[0,1,2].map(j=>der(a,j))),GW=W.map(a=>[0,1,2].map(j=>der(a,j)));
const sum=arr=>arr.reduce((a,b)=>lin(a,b),new Map),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
const Adv=G.map(row=>dot(U,row)),Uw=GW.map(row=>dot(U,row)),C=Adv.map((a,i)=>lin(L(a),Uw[i],-1n)),g=sc(dot(W,C),-1n); // denom 4096
let omega=[lin(G[2][1],G[1][2],-1n),lin(G[0][2],G[2][0],-1n),lin(G[1][0],G[0][1],-1n)];let pomega=sum([0,1,2].flatMap(i=>[0,1,2].map(j=>mul(mul(omega[i],omega[j]),G[i][j])))); // contraction sym exact, denom4096 
let Lp=sum(Adv.map((a,j)=>der(a,j))),press=sc(sum(W.map((a,j)=>der(mul(Lp,a),j))),-1n);
let advStock=dot(W,Uw); // positive u dot grad stock denom4096
let nonlinDt=sc(lin(dot(W,Adv.map(L)),dot(W,[0,1,2].map(j=>der(Lp,j)))),-1n);
let viscDt=sc(dot(W,W.map(L)),-1n),gradW2=sum(GW.flat().map(a=>mul(a,a))), diffStock=lin(gradW2,viscDt); // denominator256, ∆half |w|² = gradW² - wLw 
const avg=a=>(a.get("0,0,0")||zero)[0],iszero=m=>[...m.values()].every(v=>v[0]===0n&&v[1]===0n),eq=(a,b)=>iszero(lin(a,b,-1n));
if(!eq(lin(nonlinDt,advStock),lin(g,press)))throw Error("local nonlinear balance");
if(!eq(viscDt,lin(diffStock,gradW2,-1n)))throw Error("local viscous balance");
let Jlocal=lin(sc(g,91n),sc(pomega,303n),-1n); // numerator /(91*4096)
const powi=e=>[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]][((e%4)+4)%4];
function at(m,pt){let z=zero;for(let[k,v]of m){let e=parse(k).reduce((a,b,i)=>a+b*pt[i],0);z=cadd(z,cmul(v,powi(e)))}if(z[1]!==0n)throw Error("nonreal");return z[0]}
let rows=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){let pt=[x,y,z];rows.push({point:pt,local_g:at(g,pt).toString(),local_pomega:at(pomega,pt).toString(),local_pressure_flux:at(press,pt).toString(),local_J:at(Jlocal,pt).toString()})}
let check=rows.reduce((a,b)=>a+BigInt(b.local_J),0n);if(check!==64n*avg(Jlocal))throw Error("quadrature");
return {scope:"exact original P4 axial t0 Fourier field; normalized 2π-periodic box; point sample coordinates multiples π/2, no evolution or R3 claim",denom_g_p_flux:4096,denom_local_J:91*4096,GA_numerator:avg(g).toString(),P_numerator:avg(pomega).toString(),pressure_flux_integral_numerator:avg(press).toString(),transport_integral_numerator:avg(advStock).toString(),local_J_integral_numerator:avg(Jlocal).toString(),positive_points:rows.filter(r=>BigInt(r.local_J)>0n).length,negative_points:rows.filter(r=>BigInt(r.local_J)<0n).length,zero_points:rows.filter(r=>BigInt(r.local_J)===0n).length,nonzero_pressure_points:rows.filter(r=>BigInt(r.local_pressure_flux)!==0n).length,local_nonlinear_identity_exact:true,local_viscous_identity_exact:true,rows}
}
console.log(JSON.stringify(localAudit(),null,2));
