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
const ph=[one,I,[q(-1),q(0)],[q(0),q(-1)]],pha=(k,j)=>ph[((k*j)%4+4)%4];
function eval(A,pos,d,vec=false){let total=Z;for(let [key,v] of A){let k=kread(key),z=vec?v[0]:v,fac=pha(k[0],pos);for(let i=0;i<d;i++)fac=mul(fac,scl(I,k[0]));total=add(total,mul(z,fac))}if(total[1].n!==0n)throw Error("not real");return total[0]}
function solve(f){let o=new Map();for(let [k,v] of f){let n=k2(kread(k));if(n&&!isz(v))o.set(k,scl(v,q(1,n)));else if(!n&&!isz(v)){/* individual D_t f sources can have mean; derivative removes zero mode */}}return o}
function matAt(A,pos){return Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>{let x=sum([...A].map(([key,v])=>mul(v[i][j],pha(kread(key)[0],pos))));if(x[1].n!==0n)throw Error('real matrix');return x[0]}))}
function ep(pos){let g=matAt(G,pos),k=matAt(Kmat,pos),l=matAt(LapG,pos),g2=g.map((row,i)=>row.map((x,j)=>[0,1,2].reduce((z,h)=>z.add(g[i][h].mul(g[h][j])),q(0)))),gp=g.map((row,i)=>row.map((x,j)=>g2[i][j].neg().sub(k[i][j]).add(nu.mul(l[i][j])))),norm=g.flat().reduce((s,z)=>s.add(z.mul(z)),q(0)),normp=g.flat().reduce((s,z,i)=>s.add(z.mul(gp.flat()[i]).mul(2)),q(0));let r=eval(u,pos,0,true),rp;
let lap=q(0);for(let [z,v] of u){let kk=kread(z);let x=mul(v[0],pha(kk[0],pos));lap=lap.add(x[0].mul(-k2(kk)))}rp=eval(p0,pos,1).neg().add(nu.mul(lap));
return {r,rp,norm,normp,grad:g,gradprime:gp};}
let U=ep(1),V=ep(0),C=q(110000),cCoef=q(1,40);
let P=V.r.mul(U.norm).add(U.r.mul(V.norm)),O=U.r.mul(U.norm).add(V.r.mul(V.norm));
let Pp=V.rp.mul(U.norm).add(V.r.mul(U.normp)).add(U.rp.mul(V.norm)).add(U.r.mul(V.normp));
let Op=U.rp.mul(U.norm).add(U.r.mul(U.normp)).add(V.rp.mul(V.norm)).add(V.r.mul(V.normp));
let net=C.mul(P).sub(cCoef.mul(O)),fp=C.mul(Pp).sub(cCoef.mul(Op));
let port=x=>x instanceof Q?x.str():Array.isArray(x)?x.map(port):typeof x==="object"?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,port(v)])):x;let prod=q(0),diss=q(0);for(let [z,v] of u){let kk=k2(kread(z));prod=prod.add(ndot(v,N0.get(z)||[Z,Z,Z]).mul(kk));diss=diss.add(ndot(v,v).mul(kk*kk).mul(nu));}return port({abc,h,U,V,P,O,Pp,Op,f:net,fp,prod,diss,H:prod.sub(diss)});
}
return [[[3,-3,3,-3],3],[[3,-2,3,-2],1],[[3,-1,3,-1],-1],[[3,0,3,0],-3],[[3,-3,3,-2],2],[[3,-2,3,-3],2],[[3,-2,3,-1],0],[[3,-1,3,-2],0],[[3,-1,3,0],-2],[[3,0,3,-1],-2],[[3,0,3,1],-4],[[3,1,3,0],-4],[[3,-3,3,-1],1],[[3,-2,3,0],-1],[[3,-1,3,-3],1],[[3,-1,3,1],-3],[[3,0,3,-2],-1],[[3,1,3,-1],-3],[[3,-3,3,0],0],[[3,-2,3,1],-2],[[3,-1,3,2],-4],[[3,0,3,-3],0],[[3,1,3,-2],-2],[[3,2,3,-1],-4],[[3,-3,3,1],-1],[[3,-2,3,2],-3],[[3,1,3,-3],-1],[[3,2,3,-2],-3],[[3,-3,3,-3],4],[[3,-2,3,-2],2],[[3,-1,3,-1],0],[[3,0,3,0],-2],[[3,1,3,1],-4],[[3,-3,3,-2],3],[[3,-2,3,-3],3],[[3,-2,3,-1],1],[[3,-1,3,-2],1],[[3,-1,3,0],-1],[[3,0,3,-1],-1],[[3,0,3,1],-3]].map(x=>calc(...x));
})();
console.log(JSON.stringify(data));