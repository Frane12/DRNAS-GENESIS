// Exact arithmetic unit audit of the quartic low-advector cancellation.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]);

const C=(re=0,im=0)=>[q(re),q(im)];
const ca=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],cn=a=>[neg(a[0]),neg(a[1])],cs=(a,b)=>ca(a,cn(b)),cm=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))],cr=(a,f)=>[mul(a[0],f),mul(a[1],f)],cc=a=>[a[0],neg(a[1])],cz=a=>a[0][0]===0n&&a[1][0]===0n;
const va=(a,b)=>a.map((x,j)=>ca(x,b[j])),vs=(a,b)=>a.map((x,j)=>cs(x,b[j])),vr=(a,f)=>a.map(x=>cr(x,f)),vc=(a,f)=>a.map(x=>cm(x,f)),dot=(a,b)=>a.reduce((s,x,j)=>ca(s,cm(x,b[j])),C()),cross=(a,b)=>[cs(cm(a[1],b[2]),cm(a[2],b[1])),cs(cm(a[2],b[0]),cm(a[0],b[2])),cs(cm(a[0],b[1]),cm(a[1],b[0]))];
const kv=k=>k.map(x=>C(x)),n2=k=>k.reduce((s,x)=>s+x*x,0),dk=k=>k.join(","),pk=s=>s.split(",").map(Number),negk=k=>k.map(x=>-x),zero=()=>[C(),C(),C()];
const curl=(k,u)=>vc(cross(kv(k),u),C(0,1));
function proj(k,u){if(!n2(k))return zero();const f=cr(dot(kv(k),u),q(1,n2(k)));return vs(u,vc(kv(k),f));}
function helical(k,r,s){return [C(0,s*k[1]),C(0,-s*k[0]),C(r)];}
function plus(m,k,v){let x=dk(k);m.set(x,va(m.get(x)||zero(),v));}
function bilinear(u,v){let m=new Map();for(let [s,U] of u)for(let [t,V] of v){let p=pk(s),r=pk(t),k=p.map((x,i)=>x+r[i]);plus(m,k,proj(k,cross(U,curl(r,V))));}return new Map([...m].filter(([k,v])=>!v.every(cz)));}
function combine(u,v,f=q(1)){let m=new Map(u);for(let [s,V] of v)plus(m,pk(s),vr(V,f));return m;}
function A(u){return new Map([...u].map(([s,U])=>[s,vr(U,q(n2(pk(s))))]));}
function pair(u,v){let o=C();for(let [s,U] of u){let W=v.get(dk(negk(pk(s))));if(W)o=ca(o,dot(U,W));}if(o[1][0]!==0n)throw Error("nonreal");return o[0];}
function fmt(a){return a[1]===1n?String(a[0]):String(a[0])+"/"+String(a[1]);}
function build(amp,phase){let m=new Map();for(const [k,r,sgn,f,ph] of [[[3,0,0],3,1,q(1),C(1)],[[0,4,0],4,-1,q(1),C(1)],[[3,4,0],5,1,amp,phase]]){if(f[0]===0n)continue;const U=vc(vr(helical(k,r,sgn),f),ph);m.set(dk(k),U);m.set(dk(negk(k)),U.map(cc));}if(amp[0]!==0n){const k=[0,0,2],U=vr([C(2),C(0,2),C()],q(1,1000));m.set(dk(k),U);m.set(dk(negk(k)),U.map(cc));}return m;}
function audit(u,nu){const a=A(u),b=bilinear(u,u),w=combine(b,a,neg(nu)),bn=combine(bilinear(b,u),bilinear(u,b)),bt=combine(bilinear(w,u),bilinear(u,w));const E=mul(q(1,2),pair(u,u)),Z=pair(a,u),P=pair(a,b),D=mul(nu,pair(a,a)),H=sub(P,D),Pn=add(pair(A(b),b),pair(a,bn)),Pt=add(pair(A(w),b),pair(a,bt)),Dt=mul(mul(q(2),nu),pair(a,A(w))),Ht=sub(Pt,Dt);return {E,Z,P,D,H,Pn,Pt,Dt,Ht,generated:[...b.keys()].sort()};}
const base=audit(build(q(0),C(1)),q(1,100000000));if(base.P[0]!==0n||base.Pn[0]<=0n)throw Error("base sign");
const options=[];for(const ph of [C(1),C(-1),C(0,1),C(0,-1)]){let z=audit(build(q(1,100),ph),q(1,100000000));options.push({...z,phase:ph.map(fmt)});}
const chosen=options.find(z=>z.H[0]>0n&&z.Pn[0]>0n&&z.Ht[0]>0n);if(!chosen)throw Error("no advancing witness");
const fmtResult=o=>Object.fromEntries(Object.entries(o).map(([k,v])=>[k,k==="generated"||k==="phase"?v:fmt(v)]));
console.log(JSON.stringify({base:fmtResult(base),advancing:fmtResult(chosen)},null,2));
