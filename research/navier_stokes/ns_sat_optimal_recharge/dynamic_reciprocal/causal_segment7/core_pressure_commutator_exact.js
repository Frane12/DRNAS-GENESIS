// Node: exact rational finite mode audit. Convention u_hat = i*a at k, -i*a at -k; all averages on (2pi)^3. Imaginary fields have global i factored out.

const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);const neg=a=>[-a[0],a[1]];const sub=(a,b)=>add(a,neg(b));const mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]);const div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);const sc=(a,k)=>mul(a,R(k)); const zero=R(0);const str=a=>a[0]+"/"+a[1];
const key=k=>k.join(","); const vec=k=>k.split(",").map(Number);const k2=k=>k.reduce((s,x)=>s+x*x,0);
function addAt(M,k,v){if(!v[0])return;let a=add(M.get(k)||zero,v);if(a[0])M.set(k,a);else M.delete(k)}
function sum(...ms){let M=new Map();for(let m of ms)for(let [k,v] of m)addAt(M,k,v);return M}
function scale(M,r){let out=new Map();for(let[k,v]of M)addAt(out,k,mul(v,r));return out}
function con(a,b){let M=new Map();for(let[ka,va]of a){let k=vec(ka);for(let[kb,vb]of b){let l=vec(kb);addAt(M,key(k.map((x,j)=>x+l[j])),mul(va,vb));}}return M}
function op(M,fn){let out=new Map();for(let[k,v]of M)addAt(out,k,fn(vec(k),v));return out}
function der(M,j,sgn=1){return op(M,(k,v)=>sc(v,k[j]*sgn))}
function inv(M){return op(M,(k,v)=>k2(k)?div(v,R(k2(k))):zero)}
function IP(a,b){let v=zero;for(let[k,x]of a)v=add(v,mul(x,b.get(k)||zero));return v}
const I=[0,1,2], mat=fn=>I.map(i=>I.map(j=>fn(i,j))), dotM=(a,b)=>I.reduce((x,i)=>I.reduce((y,j)=>add(y,IP(a[i][j],b[i][j])),x),zero);
function calc(modes){
let u=I.map(()=>new Map());
for(let[k,v]of modes){if(k.reduce((s,x,j)=>s+x*v[j],0))throw Error("div");for(let j of I){addAt(u[j],key(k),R(v[j]));addAt(u[j],key(k.map(x=>-x)),R(-v[j]));}}
let A=mat((i,j)=>der(u[i],j,-1));let S=mat((i,j)=>scale(sum(A[i][j],A[j][i]),R(1,2)));let w=I.map(i=>sum(A[(i+2)%3][(i+1)%3],scale(A[(i+1)%3][(i+2)%3],R(-1))));
let q=I.map(i=>sum(...I.map(j=>con(S[i][j],w[j]))));let p=inv(sum(...I.flatMap(i=>I.map(j=>con(A[i][j],A[j][i])))));
let H=mat((i,j)=>der(der(p,i),j,-1));let Gw=mat((i,j)=>der(inv(w[i]),j));let Gq=mat((i,j)=>der(inv(q[i]),j));let GS=mat((i,j)=>sum(...I.map(l=>con(Gw[i][l],S[l][j]))));let GHp=mat((i,j)=>sum(...I.map(l=>con(Gw[i][l],H[l][j]))));
let QGS=mat((i,j)=>sum(...I.map(l=>op(GS[i][l],(k,v)=>k2(k)?mul(v,R(k[j]*k[l],k2(k))):zero))));
let gradpw=mat((i,j)=>con(der(p,i),w[j]));
let term1=mul(R(-2),dotM(GHp,Gq)),term2=mul(R(2),dotM(QGS,gradpw));
let GG=mat((j,l)=>sum(...I.map(i=>con(Gw[i][j],Gq[i][l]))));let alt1=sum(...I.flatMap(j=>I.map(l=>der(der(GG[j][l],j),l))));let alt2=scale(sum(...I.map(i=>der(sum(...I.map(j=>con(QGS[i][j],w[j]))),i))),R(-1));let alt=mul(R(-2),IP(p,sum(alt1,alt2)));if(str(alt)!==str(add(term1,term2)))throw Error("IPB");
let A2=I.reduce((x,i)=>add(x,IP(w[i],op(w[i],(k,v)=>sc(v,k2(k))))),zero);let P=I.reduce((x,i)=>add(x,IP(w[i],q[i])),zero);
let C=dotM(Gq,Gw);let U=I.reduce((x,i)=>add(x,IP(u[i],u[i])),zero);let Z=I.reduce((x,i)=>add(x,IP(w[i],w[i])),zero);
return{modes,term1:str(term1),term2:str(term2),Pcomm:str(add(term1,term2)),PcommIPB:str(alt),A:str(A2),P:str(P),C:str(C),U:str(U),Z:str(Z)};
}
const plus=[[[1,0,0],[0,2,1]],[[0,1,0],[1,0,2]],[[0,0,1],[2,1,0]],[[1,1,0],[1,-1,1]],[[1,0,1],[1,2,-1]],[[0,1,1],[1,1,-1]]];
const minus=[[[1,0,0],[0,2,-1]],[[0,1,0],[2,0,-1]],[[0,0,1],[-2,3,0]],[[1,1,0],[3,-3,0]],[[1,0,1],[-1,0,1]],[[0,1,1],[2,-3,3]]];
for(const [m,wantP,wantPcomm] of [[plus,"40/1","38476/15"],[minus,"32/1","-7232/45"]]){const r=calc(m);if(r.P!==wantP||r.Pcomm!==wantPcomm)throw Error("exact mismatch");console.log(JSON.stringify(r));}
