
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);
const q=(a,b=1)=>new Q(a,b),Z=[q(0),q(0)],I=[q(0),q(1)],one=[q(1),q(0)],add=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],mul=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],scl=(a,b)=>a.map(x=>x.mul(b)),sum=a=>a.reduce(add,Z),dot=(k,U)=>sum(k.map((j,i)=>scl(U[i],j))),rdot=(a,b)=>a[0].mul(b[0]).add(a[1].mul(b[1])),ndot=(U,V)=>U.reduce((s,u,i)=>s.add(rdot(u,V[i])),q(0));
let u=new Map();
for(let [axis,b,c] of [[1,-1,-1],[2,-1,-1]])for(let [m,C] of [[0,[q(2),q(0)]],[1,[q(b,2),q(-c,2)]],[-1,[q(b,2),q(c,2)]]])for(let sign of [-1,1]){let k=[m,0,0];k[axis]=sign;let v=[scl(C,q(1,2)),Z,Z];v[axis]=scl(C,q(-m*sign,2));if(v.some(z=>z.some(w=>w.n!==0n)))u.set(k.join(','),v)}
let h=-1;for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1]){let C=[q(0),q(-m*h,2)];u.set([m,i,j].join(','),[scl(C,q(1,4)),scl(C,q(-m*i,8)),scl(C,q(-m*j,8))])}
let p=new Map(),N=new Map();
for(let [ka,U] of u)for(let [kb,V] of u){let k=ka.split(',').map(Number),l=kb.split(',').map(Number),m=k.map((x,i)=>x+l[i]),key=m.join(','),val=scl(mul(dot(k,V),dot(l,U)),-1);p.set(key,add(p.get(key)||Z,val));let g=scl(mul(I,dot(l,U)),-1),old=N.get(key)||[Z,Z,Z];N.set(key,V.map((v,i)=>add(old[i],mul(g,v))))}
for(let [k,v] of p){let n=k.split(',').map(Number).reduce((a,b)=>a+b*b,0);if(n)p.set(k,scl(v,q(1,n)));else p.delete(k)}
const phases=[one,I,[q(-1),q(0)],[q(0),q(-1)]],pha=(k,j)=>phases[((k*j)%4+4)%4];
let pg=j=>[0,1,2].map(i=>sum([...p].map(([key,v])=>{let k=key.split(',').map(Number);return mul(mul(scl(I,k[i]),v),pha(k[0],j))})));
let vel=(j,lap=false)=>[0,1,2].map(i=>sum([...u].map(([key,v])=>{let k=key.split(',').map(Number);return scl(mul(v[i],pha(k[0],j)),lap?-k.reduce((a,b)=>a+b*b,0):1)})));
let P=q(0),A=q(0);for(let [key,U] of u){let k2=key.split(',').map(Number).reduce((a,b)=>a+b*b,0);P=P.add(ndot(U,N.get(key)||[Z,Z,Z]).mul(k2));A=A.add(ndot(U,U).mul(k2*k2))}
let nu=q(1,1000),D=nu.mul(A),H=P.sub(D),K=q(13,4),d=q(-1),r=1,s=2,ap=pg(1)[0][0].neg(),av=pg(0)[0][0].neg(),vp=nu.mul(vel(1,true)[0][0]),vv=nu.mul(vel(0,true)[0][0]);let stocks={};
for(let key of ["full","soft"]){let h=(r)=>key==="full"?q(r*r):q(r**3,r+1),dh=r=>key==="full"?q(2*r):q(r*r*(2*r+3),(r+1)**2);let delta=h(r).sub(h(s)),B=K.mul(delta).mul(d);let force=(a,b)=>K.mul(dh(r).mul(a).sub(dh(s).mul(b)).mul(d).add(delta.mul(a.sub(b))));
let p=force(ap,av),v=force(vp,vv);stocks[key]={B:B.str(),p:p.str(),visc:v.str(),Bprime:p.add(v).str()}}
const result={modes:u.size,p:p.size,U:vel(1).map(z=>z.map(v=>v.str())),V:vel(0).map(z=>z.map(v=>v.str())),pU:pg(1).map(z=>z.map(v=>v.str())),pV:pg(0).map(z=>z.map(v=>v.str())),lapU:vel(1,true).map(z=>z.map(v=>v.str())),lapV:vel(0,true).map(z=>z.map(v=>v.str())),P:P.str(),D:D.str(),H:H.str(),stocks};
console.log(JSON.stringify(result,null,2));
