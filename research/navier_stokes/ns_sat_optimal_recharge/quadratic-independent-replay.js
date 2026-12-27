// Run: node quadratic-independent-replay.js
const replay=()=>{
// Independent exact Fourier-advection verifier. No Lamb-vector or numerical derivative code.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a||1n};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
const n=x=>R(BigInt(x)),zero=[0n,1n],one=[1n,1n],pow=(x,k)=>Array.from({length:k}).reduce(a=>mul(a,x),one);
const c=(a=0,b=0)=>[n(a),n(b)], ca=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])], cs=(a,b)=>[sub(a[0],b[0]),sub(a[1],b[1])], cm=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))], cr=(a,r)=>a.map(x=>mul(x,r)), cj=a=>[a[0],neg(a[1])], mi=a=>[a[1],neg(a[0])], cz=a=>a[0][0]===0n&&a[1][0]===0n;
const key=k=>k.join(","), kvec=k=>k.split(",").map(Number), sumk=(p,q)=>p.map((x,j)=>x+q[j]),k2=k=>k.reduce((a,x)=>a+x*x,0), vv=()=>[c(),c(),c()], dotk=(a,k)=>a.reduce((s,x,j)=>ca(s,cr(x,n(k[j]))),c());
const put=(m,k,a)=>{const s=key(k),v=m.get(s)||vv();a=a.map((x,j)=>ca(x,v[j]));if(a.every(cz))m.delete(s);else m.set(s,a)};
const scaleM=(m,s)=>new Map([...m].map(([k,a])=>[k,a.map(x=>cr(x,s))]).filter(([k,a])=>!a.every(cz)));
const plus=(...ms)=>{let o=new Map;for(const m of ms)for(const [k,a] of m)put(o,kvec(k),a);return o};
const A=m=>new Map([...m].map(([k,a])=>[k,a.map(x=>cr(x,n(k2(kvec(k)))))]));
const N=(x,y)=>{let m=new Map;for(const [ks,a] of x)for(const [ls,b] of y){let p=kvec(ks),q=kvec(ls),k=sumk(p,q),s=mi(dotk(a,q));if(!cz(s))put(m,k,b.map(x=>cm(s,x)))}let out=new Map;for(const [ks,a] of m){let k=kvec(ks),s=k2(k);if(!s){if(!a.every(cz))throw Error("nonzero projected zero mode");continue}let h=dotk(a,k),v=a.map((x,j)=>cs(x,cr(h,R(BigInt(k[j]),BigInt(s)))));if(!v.every(cz))out.set(ks,v)}return out};
const inner=(x,y)=>{let out=zero;for(const [k,a] of x){let b=y.get(k);if(b)for(let j=0;j<3;j++)out=add(out,cm(cj(a[j]),b[j])[0])}return out};
const u=new Map;const input=[[[1,1,0],[1,-1,1],[4,-4,1]],[[2,0,1],[0,-1,0],[1,-1,-2]],[[3,1,1],[2,-7,1],[0,2,-2]]];
for(let [k,a,b] of input){let v=a.map((r,j)=>c(r,b[j]));if(!cz(dotk(v,k)))throw Error("divergence");put(u,k,v);put(u,k.map(x=>-x),v.map(cj))}
const two=n(2),four=n(4),eight=n(8),twelve=n(12),three=n(3);
const solve=nu=>{let au=A(u),w=plus(N(u,u),scaleM(au,neg(nu))),aw=A(w),z=plus(N(u,w),N(w,u),scaleM(aw,neg(nu))),y=plus(N(u,z),N(z,u),scaleM(N(w,w),two),scaleM(A(z),neg(nu)));
let E=div(inner(u,u),two),Z=inner(u,au),H=inner(au,w),Hp=add(inner(w,aw),inner(au,z)),Hpp=add(mul(three,inner(aw,z)),inner(au,y));
let Ep=neg(mul(nu,Z)),Epp=neg(mul(two,mul(nu,H))),Zp=mul(two,H),Zpp=mul(two,Hp);
let k=div(mul(two,E),pow(Z,2)),kp=sub(div(mul(two,Ep),pow(Z,2)),div(mul(four,mul(E,Zp)),pow(Z,3)));
let kpp=add(sub(sub(div(mul(two,Epp),pow(Z,2)),div(mul(eight,mul(Ep,Zp)),pow(Z,3))),div(mul(four,mul(E,Zpp)),pow(Z,3))),div(mul(twelve,mul(E,pow(Zp,2))),pow(Z,4)));
let V=mul(k,H),Vp=add(mul(k,Hp),mul(kp,H)),Vpp=add(add(mul(k,Hpp),mul(two,mul(kp,Hp))),mul(kpp,H));
return {E,Z,H,Hp,Hpp,V,Vp,Vpp,modes:[u.size,w.size,z.size,y.size]}};
const fmt=a=>a[0].toString()+"/"+a[1].toString();
const polynomial={H:["498","-15642"],V:["2905/69169","-91245/69169"],Vp:["1903616702/1800953253","2453686/18191447","-77308744/18191447"],Vpp:["682078282856/157883568513","-1676352594323632/16577774693865","-77398611412/4784350561","-182034859728/4784350561"]};
const rat=s=>{let [a,b]=s.split("/");return R(BigInt(a),BigInt(b||"1"))};
const ev=(p,x)=>p.reduce((r,c,i)=>add(r,mul(rat(c),pow(x,i))),zero);
const results=[];
for(const nu of [n(0),n(1),n(2),n(3),n(4),R(83n,260700n),R(83n,26070000n),R(1n,50n)]){const a=solve(nu);for(const [name,p] of Object.entries(polynomial)){if(fmt(a[name])!==fmt(ev(p,nu)))throw Error("polynomial mismatch "+name+" "+fmt(nu)+" "+fmt(a[name]));}results.push({viscosity:fmt(nu),...Object.fromEntries(Object.entries(a).filter(([k])=>k!=="modes").map(([k,v])=>[k,fmt(v)])),modes:a.modes});}
const bounds={};for(const [name,p] of Object.entries(polynomial)){let q=rat(p[0]);for(let i=1;i<p.length;i++){let c=rat(p[i]);if(c[0]<0n)q=add(q,mul(c,pow(R(1n,50n),i)))}if(q[0]<=0n)throw Error("bad lower bound");bounds[name]=fmt(q)}
return {results,bounds,polynomial,input};
};
console.log(JSON.stringify(replay(),null,2));
