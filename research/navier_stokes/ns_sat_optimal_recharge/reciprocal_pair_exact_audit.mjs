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
function build(amp,phase){let m=new Map();for(const [k,r,sgn,f,ph] of [[[3,0,0],3,1,q(1),C(1)],[[0,4,0],4,-1,q(1),C(1)],[[3,4,0],5,1,amp,phase]]){if(f[0]===0n)continue;const U=vc(vr(helical(k,r,sgn),f),ph);m.set(dk(k),U);m.set(dk(negk(k)),U.map(cc));}return m;}
function audit(u,nu){const a=A(u),b=bilinear(u,u),w=combine(b,a,neg(nu)),bn=combine(bilinear(b,u),bilinear(u,b)),bt=combine(bilinear(w,u),bilinear(u,w));const E=mul(q(1,2),pair(u,u)),Z=pair(a,u),P=pair(a,b),D=mul(nu,pair(a,a)),H=sub(P,D),Pn=add(pair(A(b),b),pair(a,bn)),Pt=add(pair(A(w),b),pair(a,bt)),Dt=mul(mul(q(2),nu),pair(a,A(w))),Ht=sub(Pt,Dt);return {E,Z,P,D,H,Pn,Pt,Dt,Ht,generated:[...b.keys()].sort()};}

function ph(k,u,s,r){return vr(va(proj(k,u),vr(curl(k,u),q(s,r))),q(1,2));}
const results=[];
const a=[-3,0,0],b=[0,-4,0],c=[3,4,0];
for(const [p,r,pr,rr] of [[[3,0,0],[0,4,0],3,4],[[-3,4,0],[6,0,0],5,6],[[0,8,0],[3,-4,0],8,5],[[-18,24,0],[21,-20,0],30,29]]){
 for(const sa of [-1,1])for(const sb of [-1,1])for(const sp of [-1,1])for(const sr of [-1,1])for(const sc of [-1,1]){
 const A=helical(a,3,sa),B=helical(b,4,sb),P=helical(p,pr,sp),Q=helical(r,rr,sr);
 const alpha=3*sa,beta=4*sb,xi=pr*sp,zeta=rr*sr,gamma=5*sc;
 const W1=q(1,9+16+25),W2=q(1,pr*pr+rr*rr+25);
 const X=cross(A,B),Y=cross(P,Q),G=dot(X,ph(c,Y,sc,5)),G2=dot(Y,ph(negk(c),X,sc,5));
 if(!cz(cs(G,G2)))throw Error("projector transpose identity");
 const direct=ca(cr(G,mul(W1,q((alpha-beta)*(beta-gamma)*(gamma-alpha)*(zeta-xi)))),cr(G2,mul(W2,q((xi-zeta)*(zeta-gamma)*(gamma-xi)*(beta-alpha)))));
 const F1=(alpha-gamma)*(beta-gamma),F2=(xi-gamma)*(zeta-gamma);
 const expected=cr(G,mul(q((alpha-beta)*(xi-zeta)),add(mul(W1,q(F1)),mul(W2,q(F2)))));
 if(!cz(cs(direct,expected)))throw Error("reciprocal sign");
 results.push({innerRadii:[pr,rr],signs:[sa,sb,sp,sr,sc],projectorResidual:"0",reciprocalResidual:"0",nonzero:!cz(direct)});
 }
}
console.log(JSON.stringify(results,null,2));
