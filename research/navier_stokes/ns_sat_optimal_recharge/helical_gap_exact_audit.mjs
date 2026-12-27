// Exact Gaussian-integer audit for helical cubic and inner-pair identities.
// No floating point, no dynamical or continuum certification by this test.
const z=(r=0n,i=0n)=>[BigInt(r),BigInt(i)];
const add=(a,b)=>z(a[0]+b[0],a[1]+b[1]),neg=a=>z(-a[0],-a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>z(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]),scale=(a,f)=>mul(a,z(f));
const va=(a,b)=>a.map((x,j)=>add(x,b[j])),vs=(a,b)=>a.map((x,j)=>sub(x,b[j])),sm=(a,f)=>a.map(x=>scale(x,f)),dot=(a,b)=>a.reduce((s,x,j)=>add(s,mul(x,b[j])),z()),cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))],iszero=a=>a[0]===0n&&a[1]===0n,veq=(a,b)=>vs(a,b).every(iszero);
const kv=k=>k.map(x=>z(x)),curl=(k,u)=>cross(kv(k),u).map(x=>mul(z(0,1),x));
function helical(k,r,s){const U=[z(0,s*k[1]),z(0,-s*k[0]),z(r)];if(!iszero(dot(kv(k),U))||!veq(curl(k,U),sm(U,s*r)))throw Error("bad eigenvector");return U;}
const triadResults=[];
for(const [x,y,r] of [[3n,4n,5n],[5n,12n,13n],[8n,15n,17n]]){
 const k=[[x,0n,0n],[0n,y,0n],[-x,-y,0n]],rad=[x,y,r];
 for(const a of [-1n,1n])for(const b of [-1n,1n])for(const c of [-1n,1n]){
  const s=[a,b,c],lambda=rad.map((v,j)=>v*s[j]),U=k.map((v,j)=>helical(v,rad[j],s[j]));
  let direct=z();
  for(let i=0;i<3;i++){const j=(i+1)%3,l=(i+2)%3;direct=add(direct,scale(dot(U[i],va(cross(U[j],curl(k[l],U[l])),cross(U[l],curl(k[j],U[j])))),lambda[i]**2n));}
  const [A,B,C]=lambda,det=dot(U[0],cross(U[1],U[2])),prod=(A-B)*(B-C)*(C-A),expected=scale(det,prod);
  if(!iszero(sub(direct,expected)))throw Error("Vandermonde mismatch");
  triadResults.push({radius:rad.map(String),helicity:s.map(String),residual:"0",nonzero:!iszero(direct)});
 }
}
const pairResults=[];
for(const [p,q,ra,rb] of [[[3n,4n,0n],[-3n,4n,0n],5n,5n],[[3n,0n,0n],[0n,4n,0n],3n,4n],[[5n,12n,0n],[-5n,12n,0n],13n,13n]]){
 for(const a of [-1n,1n])for(const b of [-1n,1n]){
  const u=helical(p,ra,a),v=helical(q,rb,b),k=p.map((x,j)=>x+q[j]),K=kv(k),kk=k.reduce((s,x)=>s+x*x,0n),d=va(cross(u,curl(q,v)),cross(v,curl(p,u))),expected=sm(cross(u,v),b*rb-a*ra);
  // scaled Leray map |k|^2 P_k, exact integer coefficients
  const proj=w=>vs(sm(w,kk),K.map(v=>mul(v,dot(K,w))));
  if(!veq(d,expected)||!veq(proj(d),proj(expected))||!iszero(dot(K,proj(d))))throw Error("inner identity mismatch");
  pairResults.push({radii:[String(ra),String(rb)],signs:[String(a),String(b)],residual:"0",projectedZero:proj(d).every(iszero)});
 }
}
console.log(JSON.stringify({triads:triadResults,pairs:pairResults},null,2));