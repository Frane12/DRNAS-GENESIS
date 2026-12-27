const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};const lcm=(a,b)=>a/gcd(a,b)*b;
const Q=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};const plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);const times=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);const inv=a=>Q(a[1],a[0]);const neg=a=>[-a[0],a[1]];const sub=(a,b)=>plus(a,neg(b));const div=(a,b)=>times(a,inv(b));const fmt=a=>a[1]===1n?String(a[0]):String(a[0])+"/"+String(a[1]);const fl=a=>Number(a[0])/Number(a[1]);
const k2=k=>k.reduce((a,x)=>a+BigInt(x*x),0n),key=k=>k.join(","),parse=s=>s.split(",").map(Number),zeros=()=>[0n,0n,0n,0n,0n,0n];
const add=(m,k,v)=>{k=key(k);let old=m.get(k)||zeros();let w=v.map((x,i)=>x+old[i]);if(w.some(x=>x!==0n))m.set(k,w);else m.delete(k)};
function reduce(d,m){let g=d;for(let v of m.values())for(let x of v)g=gcd(g,x);return {d:d/g,m:new Map([...m].map(([k,v])=>[k,v.map(x=>x/g)]))}}
function addMap(...args){let d=args.reduce((a,x)=>lcm(a,x.d),1n),m=new Map();for(let x of args)for(let [s,v]of x.m)add(m,parse(s),v.map(n=>n*d/x.d));return reduce(d,m)}
function scale(A,s){return reduce(A.d*s[1],new Map([...A.m].map(([k,v])=>[k,v.map(x=>x*s[0])])))}
function raw(A,B){let m=new Map();for(let [ps,u]of A.m)for(let[qs,v]of B.m){let p=parse(ps),q=parse(qs),k=p.map((x,i)=>x+q[i]);let rr=q.reduce((a,x,i)=>a+BigInt(x)*u[2*i],0n),ii=q.reduce((a,x,i)=>a+BigInt(x)*u[2*i+1],0n);let out=v.map((x,i)=>i%2?ii*x-rr*v[i-1]:ii*x+rr*v[i+1]);add(m,k,out)}return reduce(A.d*B.d,m)}
function proj(A){let d=[...A.m.keys()].reduce((a,s)=>lcm(a,k2(parse(s))||1n),1n),m=new Map();for(let[s,v]of A.m){let k=parse(s),n=k2(k);if(!n){add(m,k,v.map(x=>x*d));continue}let rr=k.reduce((a,x,i)=>a+BigInt(x)*v[2*i],0n),ii=k.reduce((a,x,i)=>a+BigInt(x)*v[2*i+1],0n);add(m,k,v.map((x,i)=>d/n*(n*x-BigInt(k[Math.floor(i/2)])*(i%2?ii:rr))))}return reduce(A.d*d,m)}
const B=(a,b)=>proj(raw(a,b));
function L(A,j=1){return reduce(A.d,new Map([...A.m].map(([s,v])=>[s,v.map(x=>x*k2(parse(s))**BigInt(j))])))}
function ip(A,B,j=0){let s=0n;for(let[k,v]of A.m){let z=B.m.get(k);if(z)s+=k2(parse(k))**BigInt(j)*v.reduce((a,x,i)=>a+x*z[i],0n)}return Q(s,A.d*B.d)}
const m=new Map();for(let ax of [1,2])for(let n of [-1,0,1])for(let s of [-1,1]){let k=[n,0,0];k[ax]=s;let v=n===0?[16n,0n,0n,0n,0n,0n]:[-4n,4n*BigInt(n),0n,0n,0n,0n];v[2*ax]=-BigInt(n*s)*v[0];v[2*ax+1]=-BigInt(n*s)*v[1];add(m,k,v)}
for(let n of [-1,1])for(let i of [-1,1])for(let j of [-1,1])add(m,[n,i,j],[0n,2n*BigInt(n),0n,-BigInt(i),0n,-BigInt(j)]);
const u=reduce(16n,m),nu=Q(1n,1000n),N=B(u,u),V=scale(L(u),neg(nu)),ut=addMap(N,V),NpN=addMap(B(N,u),B(u,N)),NpV=addMap(B(V,u),B(u,V)),ut2=addMap(NpN,NpV,scale(L(ut),neg(nu)));
const U=ip(u,u),Z=ip(u,u,1),A=ip(u,u,2),Bmom=ip(u,u,3),P=ip(u,N,1),GA=ip(u,N,2),Y=sub(P,times(nu,A)),Ycheck=ip(u,ut,1),PpN=plus(ip(N,N,1),ip(u,NpN,1)),PpV=plus(ip(V,N,1),ip(u,NpV,1)),Aprime=times(Q(2n),sub(GA,times(nu,Bmom))),Yp=plus(plus(PpN,PpV),neg(times(nu,Aprime))),Ypcheck=plus(ip(ut,ut,1),ip(u,ut2,1)),T=sub(Yp,div(times(Q(4n),times(Y,Y)),Z)),chi=div(times(U,Y),times(nu,times(Z,Z))),alpha=div(times(Z,Yp),times(Q(2n),times(Y,Y))),d0=div(times(U,U),times(Q(2n),times(times(nu,nu),times(Z,times(Z,Z))))),xi=fl(chi)>1?sub(Q(1n),inv(chi)):Q(0n),Ibs=times(times(xi,d0),T),Ibt=times(Ibs,div(times(Q(2n),times(nu,Z)),U));
let nh={d:N.d,m:new Map([...N.m].filter(([s,v])=>k2(parse(s))>4n))};
const exact={U,Z,A,B:Bmom,P,GA,Y,Ycheck,PpN,PpV,Aprime,Yp,Ypcheck,Talpha:T,alpha,chi,d0,xi,Ibs,Ibt,high_s3_slope_total:ip(nh,nh,3),high_viscous_s3_t2_coefficient:neg(times(nu,ip(nh,nh,4))),high_s3_viscous_norm:ip(nh,nh,4),total_s3_viscous_initial:neg(times(nu,ip(u,u,4)))};
function scalar(A,i){return reduce(A.d,new Map([...A.m].map(([s,v])=>[s,[v[2*i],v[2*i+1],0n,0n,0n,0n]]).filter(([s,v])=>v.some(x=>x!==0n))))}
function deriv(A,j){return reduce(A.d,new Map([...A.m].map(([s,v])=>{let k=BigInt(parse(s)[j]);return [s,v.map((x,i)=>i%2?k*v[i-1]:-k*v[i+1])]})))}
function mul(A,B){let m=new Map();for(let[ps,v]of A.m)for(let [qs,w]of B.m){let p=parse(ps),q=parse(qs);add(m,p.map((x,i)=>x+q[i]),[v[0]*w[0]-v[1]*w[1],v[0]*w[1]+v[1]*w[0],0n,0n,0n,0n])}return reduce(A.d*B.d,m)}
function curl(A){let m=new Map();for(let[s,v]of A.m){let k=parse(s).map(BigInt),res=zeros();for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;res[2*i]=-(k[j]*v[2*l+1]-k[l]*v[2*j+1]);res[2*i+1]=k[j]*v[2*l]-k[l]*v[2*j]}add(m,parse(s),res)}return reduce(A.d,m)}
function pressure(A){let z=raw(A,A),fac=[...z.m.keys()].reduce((a,s)=>lcm(a,k2(parse(s))||1n),1n),m=new Map();for(let[s,v]of z.m){let k=parse(s),n=k2(k);if(!n)continue;let rr=k.reduce((a,x,i)=>a+BigInt(x)*v[2*i],0n),ii=k.reduce((a,x,i)=>a+BigInt(x)*v[2*i+1],0n);add(m,k,[fac/n*ii,-fac/n*rr,0n,0n,0n,0n])}return reduce(z.d*fac,m)}
const w=curl(u),wcomp=[0,1,2].map(i=>scalar(w,i)),qv=scale(raw(w,u),Q(-1n)),q2=ip(qv,qv),p=pressure(u);
let S=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>scale(addMap(deriv(scalar(u,i),j),deriv(scalar(u,j),i)),Q(1n,2n))));
let pww=Q(0n),piso=Q(0n),sg=Q(0n),mg=Q(0n),lapP=scale(L(p),Q(-1n));
for(let i=0;i<3;i++){piso=plus(piso,times(Q(1n,3n),ip(wcomp[i],mul(lapP,wcomp[i]))));for(let j=0;j<3;j++){pww=plus(pww,ip(wcomp[i],mul(deriv(deriv(p,i),j),wcomp[j])));for(let d=0;d<3;d++){sg=plus(sg,ip(deriv(wcomp[i],d),mul(S[i][j],deriv(wcomp[j],d))));mg=plus(mg,ip(wcomp[i],mul(deriv(S[i][j],d),deriv(wcomp[j],d))))}}}
const components={stretch_q2:q2,pressure_iso:neg(piso),pressure_aniso:neg(sub(pww,piso)),visc_strain:times(Q(-2n),times(nu,sg)),visc_mixed:times(Q(-4n),times(nu,mg)),minus_nu_Ap_N:times(Q(-2n),times(nu,GA)),minus_nu_Ap_visc:times(Q(2n),times(times(nu,nu),Bmom)),normalization:neg(div(times(Q(4n),times(Y,Y)),Z))};
if(fmt(sub(q2,pww))!==fmt(PpN)||fmt(plus(components.visc_strain,components.visc_mixed))!==fmt(PpV)||fmt(Object.values(components).reduce(plus,Q(0n)))!==fmt(T))throw Error("physical split");
for(let[k,x]of Object.entries(components)){exact["Talpha_"+k]=x;exact["Ibs_"+k]=times(times(xi,d0),x)}
if(fmt(Y)!==fmt(Ycheck)||fmt(Yp)!==fmt(Ypcheck)||fmt(ip(u,N))!=="0")throw Error("check");
let out=Object.fromEntries(Object.entries(exact).map(([k,x])=>[k,{exact:fmt(x),preview:fl(x)}]));console.log(JSON.stringify({modecounts:{u:u.m.size,N:N.m.size,ut2:ut2.m.size},out},null,2));
