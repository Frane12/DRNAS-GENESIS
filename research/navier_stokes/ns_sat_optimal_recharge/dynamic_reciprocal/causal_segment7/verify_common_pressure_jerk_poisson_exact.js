const data=(function(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);
const q=(a,b=1)=>new Q(a,b),Z=[q(0),q(0)],I=[q(0),q(1)],one=[q(1),q(0)],add=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],mul=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],scl=(a,b)=>a.map(x=>x.mul(b)),sum=a=>a.reduce(add,Z),dot=(k,U)=>sum(k.map((j,i)=>scl(U[i],j))),rdot=(a,b)=>a[0].mul(b[0]).add(a[1].mul(b[1])),ndot=(U,V)=>U.reduce((s,u,i)=>s.add(rdot(u,V[i])),q(0));

function calc(abc,h){
 const nu=q(1,1000),K=q(13,4);let [b,c,e,f]=abc;
 const nonzero=v=>v.some(z=>z.some(w=>w.n!==0n)),key=k=>k.join(','),kread=k=>k.split(',').map(Number),k2=k=>k.reduce((a,b)=>a+b*b,0);
 let u=new Map();
 for(let [axis,bb,cc] of [[1,b,c],[2,e,f]])for(let [m,C] of [[0,[q(2),q(0)]],[1,[q(bb,2),q(-cc,2)]],[-1,[q(bb,2),q(cc,2)]]])for(let sign of [-1,1]){let k=[m,0,0];k[axis]=sign;let v=[scl(C,q(1,2)),Z,Z];v[axis]=scl(C,q(-m*sign,2));if(nonzero(v))u.set(key(k),v)}
 for(let m of [-1,1])for(let i of [-1,1])for(let j of [-1,1]){let C=[q(0),q(-m*h,2)];u.set(key([m,i,j]),[scl(C,q(1,4)),scl(C,q(-m*i,8)),scl(C,q(-m*j,8))])}
 const entries=A=>[...A].map(([k,v])=>[kread(k),v]);
 function conv(A,B){let N=new Map();for(let [k,U] of entries(A))for(let [l,V] of entries(B)){let m=key(k.map((x,i)=>x+l[i])),g=scl(mul(I,dot(l,U)),-1);if(g.every(x=>x.n===0n))continue;let old=N.get(m)||[Z,Z,Z];N.set(m,V.map((v,i)=>add(old[i],mul(g,v))))}return new Map([...N].filter(([k,v])=>nonzero(v)))}
 function pressure(A,B){let p=new Map();for(let [k,U] of entries(A))for(let [l,V] of entries(B)){let m=key(k.map((x,i)=>x+l[i])),val=scl(mul(dot(k,V),dot(l,U)),-1);if(val.every(x=>x.n===0n))continue;p.set(m,add(p.get(m)||Z,val))}let out=new Map();for(let [k,v] of p){if(k2(kread(k))&&v.some(x=>x.n!==0n))out.set(k,scl(v,q(1,k2(kread(k)))))}return out}
 function addVec(A,B){let N=new Map(A);for(let [k,v] of B){let old=N.get(k)||[Z,Z,Z];N.set(k,v.map((x,i)=>add(x,old[i])))}return new Map([...N].filter(([k,v])=>nonzero(v)))}
 function addSc(A,B,fac=1){let N=new Map(A);for(let [k,v] of B)N.set(k,add(N.get(k)||Z,scl(v,fac)));return new Map([...N].filter(([k,v])=>v.some(z=>z.n!==0n)))}
 function projected(N,A){let w=new Map();for(let key of new Set([...N.keys(),...A.keys()])){let k=kread(key),t=k2(k),nv=N.get(key)||[Z,Z,Z],v=A.get(key)||[Z,Z,Z],cor=t?scl(dot(k,nv),q(1,t)):Z;let z=nv.map((a,i)=>add(add(a,scl(cor,-k[i])),scl(v[i],nu.mul(-t))));if(nonzero(z)){if(dot(k,z).some(x=>x.n!==0n))throw Error("divergence");w.set(key,z)}}return w}

// Actual full generated output modes and exact pressure p_t from velocity tangent.
const N0=conv(u,u),u1=projected(N0,u),p0=pressure(u,u),p1=addSc(pressure(u1,u),pressure(u,u1));
const addK=(a,b)=>a.map((x,i)=>x+b[i]), cneg=x=>scl(x,-1), isz=x=>x.every(y=>y.n===0n);
const smapAdd=(M,k,v)=>{if(!isz(v))M.set(k,add(M.get(k)||Z,v));};
const G=new Map(),S=new Map(),om=new Map(),Kmat=new Map(),K0=new Map(),LapG=new Map();
for(let [z,v] of u){let k=kread(z),g=v.map(x=>k.map(j=>mul(x,scl(I,j))));let st=g.map((row,i)=>row.map((x,j)=>scl(add(x,g[j][i]),q(1,2))));G.set(z,g);S.set(z,st);LapG.set(z,g.map(row=>row.map(x=>scl(x,-k2(k)))));om.set(z,[add(g[2][1],cneg(g[1][2])),add(g[0][2],cneg(g[2][0])),add(g[1][0],cneg(g[0][1]))]);}
for(let [z,v] of p0){let k=kread(z),n=k2(k),A=k.map(x=>k.map(y=>scl(v,-x*y))),A0=A.map((row,i)=>row.map((x,j)=>i===j?add(x,scl(v,q(n,3))):x));Kmat.set(z,A);K0.set(z,A0);}
function trProd(A,B){let C=new Map();for(let [ka,a] of A)for(let [kb,b] of B){let c=key(addK(kread(ka),kread(kb))),v=Z;for(let i=0;i<3;i++)for(let j=0;j<3;j++)v=add(v,mul(a[i][j],b[j][i]));smapAdd(C,c,v);}return C;}
function matProd(A,B){let C=new Map();for(let [ka,a] of A)for(let [kb,b] of B){let c=key(addK(kread(ka),kread(kb))),v=a.map((row,i)=>row.map((x,j)=>sum([0,1,2].map(l=>mul(a[i][l],b[l][j])))));let old=C.get(c)||Array.from({length:3},()=>[Z,Z,Z]);C.set(c,v.map((row,i)=>row.map((x,j)=>add(x,old[i][j]))));}return C;}
function dyad(A){let C=new Map();for(let [ka,a] of A)for(let [kb,b] of A){let c=key(addK(kread(ka),kread(kb))),v=a.map(x=>b.map(y=>mul(x,y))),old=C.get(c)||Array.from({length:3},()=>[Z,Z,Z]);C.set(c,v.map((row,i)=>row.map((x,j)=>add(x,old[i][j]))));}return C;}
function scaleMap(A,f){return new Map([...A].map(([k,v])=>[k,scl(v,f)]).filter(([k,v])=>!isz(v)))}
function eqMap(a,b){for(let k of new Set([...a.keys(),...b.keys()]))if(!isz(add(a.get(k)||Z,cneg(b.get(k)||Z))))throw Error("map identity "+k);}
let qp=trProd(G,G),fs=scaleMap(trProd(matProd(S,S),S),-2),fw=scaleMap(trProd(dyad(om),S),q(-3,2)),fk=scaleMap(trProd(G,K0),-2),fv=scaleMap(trProd(G,LapG),nu.mul(2)),ft=new Map();
eqMap(addSc(fs,fw),scaleMap(trProd(matProd(G,G),G),-2));eqMap(fk,scaleMap(trProd(G,Kmat),-2));
for(let [ku,v] of u)for(let [kq,x] of qp){let z=key(addK(kread(ku),kread(kq))),val=mul(mul(scl(I,-1),dot(kread(kq),v)),x);smapAdd(ft,z,val)}
let total=addSc(addSc(addSc(addSc(fs,fw),fk),fv),ft),target=new Map([...p1].map(([k,v])=>[k,scl(v,k2(kread(k)))]));eqMap(total,target);
const ph=[one,I,[q(-1),q(0)],[q(0),q(-1)]],pha=(k,j)=>ph[((k*j)%4+4)%4];
function eval(A,pos,d,vec=false){let total=Z;for(let [key,v] of A){let k=kread(key),z=vec?v[0]:v,fac=pha(k[0],pos);for(let i=0;i<d;i++)fac=mul(fac,scl(I,k[0]));total=add(total,mul(z,fac))}if(total[1].n!==0n)throw Error("not real");return total[0]}
function solve(f){let o=new Map();for(let [k,v] of f){let n=k2(kread(k));if(n&&!isz(v))o.set(k,scl(v,q(1,n)));else if(!n&&!isz(v)){/* individual D_t f sources can have mean; derivative removes zero mode */}}return o}
let types={S:fs,omega:fw,K0:fk,nu:fv,transport:ft};let out={};for(let [g,f] of Object.entries(types)){let p=solve(f),U=eval(p,1,1).neg(),V=eval(p,0,1).neg();if(g==="transport"){U=U.sub(eval(u,1,0,true).mul(eval(p0,1,2)));V=V.sub(eval(u,0,0,true).mul(eval(p0,0,2)));}out[g]={U,V,mean:U.add(V).mul(q(1,2)),rel:U.sub(V),modes:p.size};}
let directU=eval(p1,1,1).neg().sub(eval(u,1,0,true).mul(eval(p0,1,2))),directV=eval(p1,0,1).neg().sub(eval(u,0,0,true).mul(eval(p0,0,2)));let sumU=Object.values(out).reduce((s,r)=>s.add(r.U),q(0)),sumV=Object.values(out).reduce((s,r)=>s.add(r.V),q(0));if(directU.sub(sumU).n||directV.sub(sumV).n)throw Error("jerk split");
let port=x=>x instanceof Q?x.str():Array.isArray(x)?x.map(port):typeof x==="object"?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,port(v)])):x;return port({abc,h,parts:out,total:{U:directU,V:directV,mean:directU.add(directV).mul(q(1,2)),rel:directU.sub(directV)},checks:{isotropicTrace:true,omegaSplit:true,PoissonTangent:true,endpointSum:true}});
}
return [calc([0,0,-1,1],-3),calc([2,-1,2,0],4),calc([-1,-1,-1,-1],-1)];
})();
console.log(JSON.stringify(data));