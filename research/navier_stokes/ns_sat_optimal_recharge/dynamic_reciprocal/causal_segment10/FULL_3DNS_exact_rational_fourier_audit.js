// Exact rational Fourier audit for the actual frozen original and CORE periodic witness.
// Node.js, no simulation, no FFT, all rational arithmetic. Normalized torus volume.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero denom');if(b<0n){a=-a;b=-b}if(!a)return [0n,1n];let g=gcd(a,b);return[a/g,b/g]}
const z=Q(0),one=Q(1),qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>[-a[0],a[1]],qs=(a,b)=>qa(a,qn(b)),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),qi=n=>Q(n),qstr=a=>a[1]===1n?a[0].toString():a[0]+'/'+a[1],qzero=a=>a[0]===0n;
const C=(r=z,i=z)=>[r,i],c0=C(),ca=(a,b)=>C(qa(a[0],b[0]),qa(a[1],b[1])),cn=a=>C(qn(a[0]),qn(a[1])),cs=(a,b)=>ca(a,cn(b)),cm=(a,b)=>C(qs(qm(a[0],b[0]),qm(a[1],b[1])),qa(qm(a[0],b[1]),qm(a[1],b[0]))),cc=a=>C(a[0],qn(a[1])),ci=a=>C(qn(a[1]),a[0]),cr=(a,b)=>C(qm(a[0],b),qm(a[1],b)),cz=a=>qzero(a[0])&&qzero(a[1]);
const v0=()=>[c0,c0,c0],va=(a,b)=>a.map((x,i)=>ca(x,b[i])),vn=a=>a.map(cn),vc=(a,b)=>a.map(x=>cm(x,b)),vr=(a,b)=>a.map(x=>cr(x,b)),vd=(a,b)=>a.reduce((s,x,i)=>ca(s,cm(x,b[i])),c0),dk=(a,k)=>a.reduce((s,x,i)=>ca(s,cr(x,qi(k[i]))),c0),vz=a=>a.every(cz);
const key=k=>k.join(','),vec=k=>k.split(',').map(Number),lam=k=>k.reduce((s,x)=>s+x*x,0),addk=(p,q)=>p.map((x,i)=>x+q[i]);
function put(a,k,v){let x=va(a.get(key(k))||v0(),v);if(vz(x))a.delete(key(k));else a.set(key(k),x)}
function mscalar(a,b){let o=new Map;for(const [k,v]of a)put(o,vec(k),vr(v,b));return o}
function madd(...as){let o=new Map;for(let a of as)for(let [k,v]of a)put(o,vec(k),v);return o}
function mapk(a,f){let o=new Map;for(let [k,v]of a)put(o,vec(k),f(vec(k),v));return o}
function B(a,b){let o=new Map;for(let [pk,p]of a)for(let [qk,q]of b){let m=vec(qk),c=ci(dk(p,m));if(!cz(c))put(o,addk(vec(pk),m),vc(q,c))}return o}
function proj(a){return mapk(a,(k,v)=>{let l=lam(k);if(!l)return v;let d=cr(dk(v,k),Q(1,l));return v.map((c,i)=>cs(c,cr(d,qi(k[i]))))})}
function L(a){return mapk(a,(k,v)=>vr(v,qi(lam(k))))}
function deriv(a,j){return mapk(a,(k,v)=>v.map(x=>cr(ci(x),qi(k[j]))))}
function curl(a){return mapk(a,(k,v)=>[cs(cr(v[2],qi(k[1])),cr(v[1],qi(k[2]))),cs(cr(v[0],qi(k[2])),cr(v[2],qi(k[0]))),cs(cr(v[1],qi(k[0])),cr(v[0],qi(k[1])))].map(ci))}
function inner(a,b){let o=z;for(let [k,v]of a){let w=b.get(k);if(w)o=qa(o,vd(v.map(cc),w)[0])}return o}
function pressure(a,b){let o=new Map;for(let [pk,p]of a)for(let [qk,q]of b){let k=addk(vec(pk),vec(qk)),l=lam(k);if(!l)continue;let c=cr(cm(dk(p,k),dk(q,k)),Q(-1,l));o.set(key(k),ca(o.get(key(k))||c0,c))}return o}
function gradp(p){let o=new Map;for(let [k,v]of p)put(o,vec(k),vec(k).map(x=>cr(ci(v),qi(x))));return o}
function mode(a,k,v){put(a,k,v);put(a,k.map(x=>-x),v.map(cc))}
function split(u,lo,mid){let a=[new Map,new Map,new Map];for(let [k,v] of u){let l=lam(vec(k));a[l<=lo?0:l<=mid?1:2].set(k,v)}return a}
function assert0(a,n){if(!qzero(a))throw Error(n+': '+qstr(a))}
function assertMap(a,n){if(a.size)throw Error(n+': '+a.size)}
function audit(u,name,lo,mid){
 const nu=Q(1,100000000),U=inner(u,u),Lu=L(u),Z=inner(u,Lu),A=inner(Lu,Lu),adv=B(u,u),N=mscalar(proj(adv),Q(-1)),pgrad=gradp(pressure(u,u)),ut=madd(N,mscalar(Lu,qn(nu))),Nt=mscalar(proj(madd(B(ut,u),B(u,ut))),Q(-1)),omega=curl(u);
 assertMap(madd(N,adv,pgrad),'pressure/Leray equivalence');assert0(inner(u,N),'kinetic neutrality');assert0(inner(u,pgrad),'pressure neutrality');assert0(inner(Lu,pgrad),'enstrophy pressure neutrality');
 let Up=qm(qi(2),inner(u,ut)),Zp=qm(qi(2),inner(Lu,ut)),stretch=qm(qi(2),inner(omega,B(omega,u))),gradprod=z;
 for(let j=0;j<3;j++){let g=deriv(u,j);gradprod=qa(gradprod,inner(g,B(g,u)))}
 assert0(qa(Up,qm(qm(qi(2),nu),Z)),'energy ODE');
 assert0(qs(qa(Zp,qm(qm(qi(2),nu),A)),stretch),'vorticity ODE');
 assert0(qa(stretch,qm(qi(2),gradprod)),'gradient-vorticity equivalence');
 let ut2=inner(ut,ut),nprime=qn(inner(Nt,u)),neutralR=qs(nprime,qa(ut2,qm(nu,qm(Q(1,2),Zp))));assert0(neutralR,'force neutrality tangent');
 let bs=split(u,lo,mid),T=Array.from({length:3},()=>Array.from({length:3},()=>Array(3).fill(z))),Psum=new Map;for(let i=0;i<3;i++)for(let j=0;j<3;j++){
   let pg=gradp(pressure(bs[i],bs[j]));assert0(inner(u,pg),'individual scalar pressure neutrality');Psum=madd(Psum,pg);for(let m=0;m<3;m++)T[i][j][m]=qm(Q(-2),inner(bs[i],B(bs[m],bs[j])));
 }
 assertMap(madd(Psum,mscalar(pgrad,Q(-1))),'9 donor pressure reconstruction');
 let bsum=z;for(let i=0;i<3;i++){let t=z;for(let j=0;j<3;j++)for(let m=0;m<3;m++){assert0(qa(T[i][j][m],T[j][i][m]),'27 transfer antisymmetry');t=qa(t,T[i][j][m])}
 assert0(qs(t,qm(qi(2),inner(bs[i],N))),'band transfer reconstruction');bsum=qa(bsum,t)}
 assert0(bsum,'total transfer');
 return {name,modes:u.size,force_modes:N.size,force_tangent_modes:Nt.size,U:qstr(U),Z:qstr(Z),A:qstr(A),Uprime:qstr(Up),Zprime:qstr(Zp),stretch:qstr(stretch),gradient_cubic:qstr(gradprod),ut2:qstr(ut2),minus_Nt_u:qstr(nprime),force_tangent_neutrality_residual:qstr(neutralR),band_thresholds_squared:[lo,mid],T_27:T.map(a=>a.map(b=>b.map(qstr))),status:'all exact residuals zero'}
}
let u=new Map, v=new Map, a=Q;
mode(u,[3,0,0],[C(),C(z,a(-3)),C(a(3))]);mode(u,[0,4,0],[C(z,a(-4)),C(),C(a(4))]);mode(u,[3,4,0],[C(z,a(-1,25)),C(z,a(3,100)),C(a(-1,20))]);mode(u,[0,0,2],[C(a(1,500)),C(z,a(1,500)),C()]);
mode(v,[0,0,1],[C(one),C(z,a(-1,2)),C()]);mode(v,[0,1,0],[C(a(1,20)),C(),C()]);mode(v,[1,0,0],[C(),C(a(1,20)),C()]);mode(v,[1,1,0],[C(z,a(1,20)),C(z,a(-1,20)),C()]);
const result={scope:'exact rational periodic Fourier initial states, not finite-time evolution or R3 localization',nu:'1/100000000',cases:[audit(u,'NEMESIS frozen origin',4,16),audit(v,'CORE adverse periodic precursor',1,2)]};

console.log(JSON.stringify(result,null,2));
