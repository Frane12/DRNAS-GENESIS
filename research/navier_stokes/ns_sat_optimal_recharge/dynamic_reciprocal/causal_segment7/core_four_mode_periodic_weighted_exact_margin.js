// Reproducible deterministic finite Fourier + rational coefficients periodic matched pressure audit.
// Run node; all floating operations except rational conversion are elementary IEEE binary64.
// Error enclosure is in companion CORE_TWO_SCALE_LOCALIZATION_CERTIFICATE.md.
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a}, R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!a)return [0n,1n];let g=gcd(a,b);return[a/g,b/g]}, ra=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), rm=(a,b)=>R(a[0]*b[0],a[1]*b[1]), rn=a=>[-a[0],a[1]], fl=a=>Number(a[0])/Number(a[1]), zero=R(0), zv=[zero,zero,zero], addv=(a,b)=>a.map((x,i)=>ra(x,b[i])), mulv=(a,s)=>a.map(x=>rm(x,s)), dvi=(a,b)=>a.reduce((s,x,i)=>ra(s,rm(x,R(b[i]))),zero), cr=(k,a)=>[ra(rm(R(k[1]),a[2]),rn(rm(R(k[2]),a[1]))),ra(rm(R(k[2]),a[0]),rn(rm(R(k[0]),a[2]))),ra(rm(R(k[0]),a[1]),rn(rm(R(k[1]),a[0])))], key=a=>a.join(","), kk=s=>s.split(",").map(Number), plus=(a,b)=>a.map((x,i)=>x+b[i]), minus=a=>a.map(x=>-x), k2=k=>k.reduce((s,x)=>s+x*x,0), insert=(m,k,a)=>m.set(key(k),addv(m.get(key(k))||zv,a)), ins=(m,k,a)=>m.set(key(k),ra(m.get(key(k))||zero,a)), clean=m=>new Map([...m].filter(([s,a])=>a.some(x=>x[0]))), rows=[[[1,-1,0],[2,2,4]],[[1,-1,1],[-1,3,4]],[[1,0,0],[0,-1,-2]],[[0,1,0],[1,0,2]]];
let U=new Map();for(let i=0;i<rows.length;i++){let[k,a]=rows[i];a=a.map(v=>rm(R(v),i===0?R(133,125):R(1)));insert(U,k,a);insert(U,minus(k),a)}
let W=new Map([...U].map(([s,a])=>[s,cr(kk(s),a)])), Q=new Map();
for(let[s,b]of W)for(let[t,a]of U){let k=kk(s),l=kk(t);insert(Q,plus(k,l),mulv(a,rn(dvi(b,l))))}
let V=clean(new Map([...Q].filter(([s])=>k2(kk(s))).map(([s,a])=>{let k=kk(s);return[s,mulv(cr(k,a),R(1,k2(k)))]})));
function hess(A,sign){let F=new Map();for(let[s,a]of A)for(let[t,b]of A){let k=kk(s),l=kk(t);ins(F,plus(k,l),rm(R(sign),rm(dvi(a,l),dvi(b,k))))}let H=[],l1=zero;for(let[s,f]of F){let k=kk(s),d=k2(k);if(d&&f[0]){let h=[];for(let i=0;i<3;i++)for(let j=i;j<3;j++){let v=rm(f,R(-k[i]*k[j],d));l1=ra(l1,v[0]<0n?rn(v):v);if(v[0].toString().length>100||v[1].toString().length>100)throw Error("unexpected coefficient size");h.push(fl(v))}H.push([k,h])}}return [H,l1]}
let [H0,L0]=hess(U,-1),[Hr,Lr]=hess(V,1),WW=[...W].map(([s,a])=>[kk(s),a.map(fl)]);if(!(L0[0]<400n*L0[1]&&Lr[0]<2700n*Lr[1]))throw Error("l1 bound");
let N=96, cs=[],sn=[];
for(let n=0;n<N;n++){let m=n<=N/2?n:n-N,x=2*3.141592653589793*m/N, x2=x*x,c=1,s=x,tc=1,ts=x;for(let j=1;j<=20;j++){tc*=-x2/((2*j-1)*(2*j));ts*=-x2/((2*j)*(2*j+1));c+=tc;s+=ts}cs.push(c);sn.push(s)}
let mod=x=>(x%N+N)%N;
function logx(v){let e=0;while(v>2){v*=.5;e++}function l(v){let y=(v-1)/(v+1),t=y,s=0,yy=y*y;for(let j=0;j<30;j++){s+=t/(2*j+1);t*=yy}return 2*s}return l(v)+e*l(2)}
const groups=A=>{let m=new Map();for(let[k,a]of A){let z=k[2];if(!m.has(z))m.set(z,[]);m.get(z).push([k,a])}return [...m]}, GW=groups(WW),G0=groups(H0),GR=groups(Hr);
function partial(G,x,y,d){return G.map(([z,rows])=>{let c=Array(d).fill(0),s=Array(d).fill(0);for(let[k,a]of rows){let h=mod(k[0]*x+k[1]*y);for(let j=0;j<d;j++){c[j]+=a[j]*cs[h];s[j]+=a[j]*sn[h]}}return[z,c,s]})}
function at(P,z,d,imag=false){let a=Array(d).fill(0);for(let[k,c,s]of P){let h=mod(k*z);for(let i=0;i<d;i++)a[i]+=imag?-(c[i]*sn[h]+s[i]*cs[h]):c[i]*cs[h]-s[i]*sn[h]}return a}
let Z=176+96*(133/125)**2, sums={rho:0,B:0,C0:0,h0:0,hr:0,bh0:0,bhr:0};function contract(w,h){return -(h[0]*w[0]*w[0]+2*h[1]*w[0]*w[1]+2*h[2]*w[0]*w[2]+h[3]*w[1]*w[1]+2*h[4]*w[1]*w[2]+h[5]*w[2]*w[2])/Z}
for(let x=0;x<N;x++)for(let y=0;y<N;y++){let pw=partial(GW,x,y,3),p0=partial(G0,x,y,6),pr=partial(GR,x,y,6);for(let z=0;z<N;z++){let w=at(pw,z,3,true),h0=contract(w,at(p0,z,6)),hr=contract(w,at(pr,z,6)),rho=w.reduce((s,x)=>s+x*x,0)/Z,b=logx(1+16*rho);sums.rho+=rho;sums.B+=rho*b;sums.C0+=rho-b/16;sums.h0+=h0;sums.hr+=hr;sums.bh0+=b*h0;sums.bhr+=b*hr}}
for(let k in sums)sums[k]/=N**3;let Be=sums.B-sums.C0;
console.log(JSON.stringify({N,modes:[H0.length,Hr.length],l1:[fl(L0),fl(Lr)],sums,Be,weighted:[(sums.bh0-sums.C0*sums.h0)/Be,(sums.bhr-sums.C0*sums.hr)/Be]},null,2));
if(!(sums.B>3.3096&&sums.B<3.3098&&sums.C0>.8537&&sums.C0<.8540&&sums.bh0> -24.062&&sums.bh0< -24.061&&sums.bhr>47.468&&sums.bhr<47.470))throw Error("sample interval");
