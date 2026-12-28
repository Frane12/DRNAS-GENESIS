// Exact Gaussian-integer Fourier verification of the signed G Euler tangent.
const C=(r=0n,i=0n)=>[BigInt(r),BigInt(i)];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const sc=(a,n)=>[a[0]*BigInt(n),a[1]*BigInt(n)];
const conj=a=>[a[0],-a[1]];
const zero=()=>[C(),C(),C()];
const key=k=>k.join(",");
const kv=k=>k.split(",").map(Number);
const vadd=(a,b)=>a.map((x,i)=>add(x,b[i]));
const vsc=(a,z)=>a.map(x=>mul(x,z));
const dot=(a,k)=>a.reduce((z,x,i)=>add(z,sc(x,k[i])),C());
const put=(m,k,v)=>{k=key(k);m.set(k,vadd(m.get(k)||zero(),v));};
const u=new Map();
for(const [x,y,c] of [[1,0,C(1)],[0,1,C(0,1)],[1,1,C(1)],[2,1,C(1)]]){
 const p=[x,y,0],v=vsc([C(-y),C(x),C(0)],c);
 u.set(key(p),v);u.set(key(p.map(x=>-x)),v.map(conj));
}
function adv(a,b){
 const r=new Map();
 for(const [pk,up] of a) for(const [qk,vq] of b){
 const p=kv(pk),q=kv(qk),k=p.map((x,i)=>x+q[i]);
 put(r,k,vsc(vq,mul(C(0,1),dot(up,q))));
 }
 return r;
}
const G=adv(u,u);
const byD=new Map();
for(const [k,v] of G){
 const p=kv(k),d=p.reduce((s,x)=>s+x*x,0);
 if(!d){if(v.some(z=>z[0]||z[1]))throw Error("nonzero mean G");continue;}
 const q=dot(v,p),Nnum=v.map((z,i)=>add(sc(z,-d),sc(q,p[i])));
 if(!byD.has(d))byD.set(d,new Map());
 byD.get(d).set(k,Nnum);
}
const groups={};let num=0n,den=1n;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n;}
for(const [d,N] of [...byD].sort((a,b)=>a[0]-b[0])){
 const V=adv(N,u),W=adv(u,N);let s=C();
 for(const [k,g] of G){const v=vadd(V.get(k)||zero(),W.get(k)||zero());for(let i=0;i<3;i++)s=add(s,mul(conj(g[i]),v[i]));}
 if(s[1])throw Error("nonreal pairing");
 groups[d]=s[0].toString();num=num*BigInt(d)+s[0]*den;den*=BigInt(d);const h=gcd(num,den);num/=h;den/=h;
}
console.log(JSON.stringify({groups,pairing:num.toString()+"/"+den.toString(),negatedPairing:(-num).toString()+"/"+den.toString()},null,2));
