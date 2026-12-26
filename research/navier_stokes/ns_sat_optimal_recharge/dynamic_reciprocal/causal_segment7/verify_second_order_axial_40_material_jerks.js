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
const N0=conv(u,u),u1=projected(N0,u),N1=addVec(conv(u1,u),conv(u,u1)),u2=projected(N1,u1);const p0=pressure(u,u),p1=addSc(pressure(u1,u),pressure(u,u1));
 function checkPoisson(N,p){for(let key of new Set([...N.keys(),...p.keys()])){let k=kread(key),a=mul(I,dot(k,N.get(key)||[Z,Z,Z])),b=scl(p.get(key)||Z,-k2(k));if(a.some((x,i)=>x.sub(b[i]).n!==0n))throw Error("Poisson divergence mismatch")}}
 checkPoisson(N0,p0);checkPoisson(N1,p1);
 const ph=[one,I,[q(-1),q(0)],[q(0),q(-1)]],pha=(k,j)=>ph[((k*j)%4+4)%4];
 function evalSc(A,pos,d,lap=0,vec=false){let total=Z;for(let [key,v] of A){let k=kread(key),z=vec?v[0]:v,fac=pha(k[0],pos);for(let i=0;i<d;i++)fac=mul(fac,scl(I,k[0]));if(lap)fac=scl(fac,(-k2(k))**lap);total=add(total,mul(z,fac))}if(total[1].n!==0n)throw Error("not real");return total[0]}
function end(pos){let r=evalSc(u,pos,0,0,true),force=(n,d,type)=>type==="p"?evalSc([p0,p1][n],pos,d+1).neg():evalSc([u,u1][n],pos,d,1,true).mul(nu);
let a=force(0,0,"p").add(force(0,0,"v")),out={r,a};for(let typ of ["p","v"]){let z=force(0,0,typ),j=force(1,0,typ).add(r.mul(force(0,1,typ)));out[typ]={a:z,j};}
out.j=out.p.j.add(out.v.j);let d=(n,k)=>evalSc([u,u1,u2][n],pos,k,0,true);
let aa=d(1,0).add(r.mul(d(0,1))),jj=d(2,0).add(r.mul(2).mul(d(1,1))).add(r.mul(r).mul(d(0,2))).add(a.mul(d(0,1)));
if(aa.sub(a).n||jj.sub(out.j).n)throw Error("material velocity recurrence mismatch");return out}
 let U=end(1),V=end(0),Qd=U.r.sub(V.r),F=U.a.sub(V.a),J=U.j.sub(V.j);
 const delta=(fn)=>fn(U).sub(fn(V));
 function hh(s,soft){if(!soft)return [s.mul(s),s.mul(2),q(2),q(0)];let z=s.add(1),inv=q(1).div(z);return [s.mul(s).sub(s).add(1).sub(inv),s.mul(2).sub(1).add(inv.mul(inv)),q(2).sub(inv.mul(inv).mul(inv).mul(2)),inv.mul(inv).mul(inv).mul(inv).mul(6)]}
function calcB(soft){let H=delta(o=>hh(o.r,soft)[0]),Hp=delta(o=>hh(o.r,soft)[1].mul(o.a)),B=K.mul(H).mul(Qd),Bp=K.mul(Hp.mul(Qd).add(H.mul(F))),parts={};for(let g of ["p","v"]){let C=delta(o=>hh(o.r,soft)[1].mul(o[g].a)),ag=delta(o=>o[g].a);parts[g]=[K.mul(C.mul(Qd).add(H.mul(ag)))];}if(parts.p[0].add(parts.v[0]).sub(Bp).n)throw Error("B split");return {B,Bp,parts,raw:{Sprime:{3:Bp.mul(8),4:Qd.mul(B).mul(-48)}}};}
let full=calcB(false),soft=calcB(true);
let P=q(0),D=q(0);for(let [key,U] of u){let kk=k2(kread(key));P=P.add(ndot(U,N0.get(key)||[Z,Z,Z]).mul(kk));D=D.add(ndot(U,U).mul(kk*kk).mul(nu));}let H=P.sub(D);
 let port=x=>x instanceof Q?x.str():Array.isArray(x)?x.map(port):typeof x==="object"?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,port(v)])):x;
 return port({abc,h,nu,H:H.str(),P:P.str(),D:D.str(),support:{u:u.size,u1:u1.size,u2:u2.size,p:p0.size,p1:p1.size},U,V,q:Qd,qprime:F,qsecond:J,full,soft});
}
return [[[0,-1,2,-2],4],[[1,-2,1,0],3],[[1,-1,1,-1],3],[[1,0,2,-2],4],[[2,-2,0,0],3],[[2,-2,2,2],3],[[2,-1,1,-1],4],[[2,0,0,-2],3],[[2,0,2,0],3],[[2,2,2,-2],3],[[-1,-2,2,-1],3],[[0,-1,2,-1],3],[[1,-2,2,0],4],[[1,-1,2,-1],4],[[1,0,2,-1],3],[[2,-2,1,0],4],[[2,-1,-1,-2],3],[[2,-1,1,0],3],[[2,0,1,-2],4],[[2,1,1,-2],3],[[0,-2,2,0],3],[[1,-2,1,-1],4],[[1,-1,1,-2],4],[[1,0,1,-2],3],[[2,-2,0,-1],4],[[2,-2,2,1],4],[[2,-1,0,-1],3],[[2,-1,2,1],3],[[2,0,2,-1],4],[[2,1,2,-1],3],[[0,-2,2,-1],4],[[0,0,2,-2],3],[[1,-2,2,1],3],[[1,-1,2,0],3],[[1,1,2,-2],3],[[2,-2,1,1],3],[[2,-1,0,-2],4],[[2,-1,2,0],4],[[2,0,1,-1],3],[[2,1,2,-2],4]].map(x=>calc(...x));
})();

console.log(JSON.stringify(data));