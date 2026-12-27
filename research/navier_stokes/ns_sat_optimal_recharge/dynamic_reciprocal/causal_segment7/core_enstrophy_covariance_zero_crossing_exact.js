// Node: exact rational complete Fourier convolutions, mean torus integrals.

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

const ipV=(a,b)=>I.reduce((x,i)=>add(x,IP(a[i],b[i])),zero);
const prodV=(a,b)=>sum(...I.map(i=>con(a[i],b[i])));
const prodM=(a,b)=>sum(...I.flatMap(i=>I.map(j=>con(a[i][j],b[i][j]))));
const dd=(a,b)=>sub(mul(a[0],b[1]),mul(a[1],b[0]));
const fields=(u)=>{let A=mat((i,j)=>der(u[i],j,-1));let S=mat((i,j)=>scale(sum(A[i][j],A[j][i]),R(1,2)));let w=I.map(i=>sum(A[(i+2)%3][(i+1)%3],scale(A[(i+1)%3][(i+2)%3],R(-1))));let q=I.map(i=>sum(...I.map(j=>con(S[i][j],w[j]))));let dw=mat((i,j)=>der(w[i],j));return {A,S,w,q,dw};};
function calc(modes,extra=false){
let u=I.map(()=>new Map());for(let[k,v]of modes){if(k.reduce((s,x,j)=>s+x*v[j],0))throw Error("div");for(let j of I){addAt(u[j],key(k),R(v[j]));addAt(u[j],key(k.map(x=>-x)),R(-v[j]));}}
let {A,S,w,q,dw}=fields(u);let U=ipV(u,u),Z=ipV(w,w),A2=dotM(dw,dw),P=ipV(w,q);
let Ws=prodV(w,w), Ps=prodV(w,q), Ds=scale(prodM(dw,dw),R(-1)); // dw imaginary; actual squared has - sign
let a=IP(Ws,Ps),b=IP(Ws,Ds),V4=IP(Ws,Ws); // real fields even 
let n=sub(mul(Z,a),mul(P,V4)),d=sub(mul(Z,b),mul(A2,V4));
if(!d[0]||!n[0])return null;let nu=div(n,d);if(nu[0]<=0n)return null;
let Y=sub(P,mul(nu,A2)),chi=div(mul(U,Y),mul(nu,mul(Z,Z)));if(chi[0]<=chi[1])return null;
let conv=I.map(i=>sum(...I.map(j=>con(u[j],A[i][j])))); // imaginary coefficient
let proj=I.map(i=>sum(...I.map(j=>op(conv[j],(k,v)=>k2(k)?mul(v,R((i===j?k2(k):0)-k[i]*k[j],k2(k))):v))));
let ut=I.map(i=>sum(scale(proj[i],R(-1)),scale(op(u[i],(k,v)=>sc(v,k2(k))),neg(nu))));
let ft=fields(ut);let wt=ft.w;let dwt=ft.dw;let qt=I.map(i=>sum(...I.map(j=>sum(con(ft.S[i][j],w[j]),con(S[i][j],wt[j])))));
let Wst=scale(prodV(w,wt),R(2));let Pst=sum(prodV(wt,q),prodV(w,qt));let Dst=scale(prodM(dw,dwt),R(-2));
let Zt=mul(R(2),ipV(w,wt));let Pt=add(ipV(wt,q),ipV(w,qt));let At=mul(R(2),dotM(dw,dwt));let Yt=sub(Pt,mul(nu,At));
if(str(Zt)!==str(mul(R(2),Y)))throw Error("Z law");
let at=add(IP(Wst,Ps),IP(Ws,Pst)),bt=add(IP(Wst,Ds),IP(Ws,Dst)),V4t=mul(R(2),IP(Ws,Wst));
let Nt=sub(add(mul(Zt,sub(a,mul(nu,b))),mul(Z,sub(at,mul(nu,bt)))),add(mul(Yt,V4),mul(Y,V4t)));
let Ct=div(Nt,mul(Z,mul(Z,Z)));

let pressure=inv(sum(...I.flatMap(i=>I.map(j=>con(A[i][j],A[j][i])))));
let F=mat((i,j)=>sum(con(der(pressure,i),w[j]),scale(sum(...I.map(l=>con(A[i][l],dw[j][l]))),mul(R(2),nu))));
let divF=I.map(i=>scale(sum(...I.map(j=>der(F[i][j],j))),R(-1)));
let dq=mat((i,j)=>der(q[i],j));let dwA=mat((i,j)=>sum(...I.map(l=>con(dw[i][l],A[l][j]))));
let hessw=I.flatMap(i=>I.flatMap(j=>I.map(l=>der(der(w[i],j),l,-1))));
let hesssq=sum(...hessw.map(m=>con(m,m)));
let T=scale(sum(prodV(q,q),scale(prodM(dw,dq),mul(R(4),nu)),scale(prodM(dw,dwA),mul(R(-2),nu)),scale(hesssq,mul(R(2),mul(nu,nu))),scale(prodV(w,divF),R(-1))),div(R(1),Z));
let rho=scale(Ws,div(R(1),Z));let f=scale(sum(Ps,scale(Ds,neg(nu))),div(R(1),Z));let kb=div(Y,Z);let g=sum(f,scale(rho,neg(kb)));let rho2=IP(rho,rho);
let Tterm=sub(IP(rho,T),mul(rho2,T.get("0,0,0")||zero));let gterm=mul(R(2),IP(g,g));let diff=mul(R(-2),mul(nu,I.reduce((x,j)=>add(x,IP(der(rho,j),der(g,j))),zero)));
let Ct2=add(add(Tterm,gterm),diff);
if(str(Ct2)!==str(Ct))throw Error("C deriv mismatch "+str(Ct2)+" != "+str(Ct));
return {Tterm:str(Tterm),gterm:str(gterm),diff:str(diff),Ct2:str(Ct2),modes,U:str(U),Z:str(Z),A:str(A2),P:str(P),nu:str(nu),chi:str(chi),n:str(n),d:str(d),Ct:str(Ct),Zt:str(Zt),Yt:str(Yt)};
}
const witnesses=[{"modes":[[[1,0,0],[0,0,3]],[[0,1,0],[-1,0,1]],[[0,0,1],[-2,2,0]],[[1,1,0],[1,-1,-2]],[[1,0,1],[-3,2,3]],[[0,1,1],[-1,-1,1]]],"U":"100/1","Z":"162/1","A":"286/1","P":"44/1","nu":"2593/427565","chi":"5577550/210033","n":"-41488/1","d":"-6841040/1","Ct":"2609751948690364012/291461104005489675","Zt":"36142524/427565","Yt":"827500048629836/548435487675"},{"modes":[[[1,0,0],[0,-2,-1]],[[0,1,0],[3,0,3]],[[0,0,1],[-3,-3,0]],[[1,1,0],[-2,2,-3]],[[1,0,1],[0,0,0]],[[0,1,1],[-2,0,0]]],"U":"124/1","Z":"166/1","A":"250/1","P":"126/1","nu":"975/38498","chi":"573562/26975","n":"-163800/1","d":"-6467664/1","Ct":"-75129541346147113/3177912104396805","Zt":"4606998/19249","Yt":"17265448414693/5557860015"}];
for (const w of witnesses){const r=calc(w.modes);for(const field of ["U","Z","A","P","nu","chi","n","d","Ct","Zt","Yt"])if(r[field]!==w[field])throw Error("exact mismatch "+field);console.log(JSON.stringify(r));}
