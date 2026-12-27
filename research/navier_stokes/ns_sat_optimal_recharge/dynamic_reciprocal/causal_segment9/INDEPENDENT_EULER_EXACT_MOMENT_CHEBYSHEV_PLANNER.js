function exactEulerMoments(field){
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a}
function Q(a,b=1n){if(typeof a==="string"){let p=a.split("/");a=BigInt(p[0]);b=BigInt(p[1]||1)}else{a=BigInt(a);b=BigInt(b)}if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qn=a=>[-a[0],a[1]],qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),str=a=>a[0]+"/"+a[1],abs=a=>a<0n?-a:a,ca=(a,b)=>[a[0]+b[0],a[1]+b[1]],cm=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cs=(a,b)=>[a[0]*b,a[1]*b],cn=a=>[-a[0],-a[1]],ci=a=>[-a[1],a[0]],cnorm=a=>a[0]*a[0]+a[1]*a[1],cz=()=>[0n,0n],vz=()=>[cz(),cz(),cz()],va=(a,b)=>a.map((v,i)=>ca(v,b[i])),vs=(a,s)=>a.map(v=>cs(v,s)),vc=(a,s)=>a.map(v=>cm(v,s)),dot=(a,b)=>a.reduce((z,v,i)=>ca(z,cm(v,b[i])),cz()),cross=(k,v)=>[ca(cs(v[2],BigInt(k[1])),cn(cs(v[1],BigInt(k[2])))),ca(cs(v[0],BigInt(k[2])),cn(cs(v[2],BigInt(k[0])))),ca(cs(v[1],BigInt(k[0])),cn(cs(v[0],BigInt(k[1]))))],key=k=>k.join(","),kp=k=>k.split(",").map(Number),plus=(a,b)=>a.map((v,i)=>v+b[i]),zero="0,0,0",norm=A=>[...A.values()].reduce((z,a)=>z+a.reduce((v,x)=>v+cnorm(x),0n),0n);
let D=1n;for(let[k,v]of field.exact_modes)for(let a of v)for(let s of a){let d=Q(s)[1];D=D/gcd(D,d)*d}
let U=new Map(field.exact_modes.map(([k,a])=>[key(k),a.map(v=>v.map(t=>{let[n,d]=Q(t);return n*(D/d)}))])),W=new Map([...U].map(([k,a])=>[k,cross(kp(k),a).map(ci)])),Z=norm(W),q=new Map();
for(let[k,w]of W)for(let[l,u]of U){let h=key(plus(kp(k),kp(l))),s=ci(w.reduce((z,a,i)=>ca(z,cs(a,BigInt(kp(l)[i]))),cz()));q.set(h,va(q.get(h)||vz(),vc(u,s)))}
function conv(A,B){let C=new Map;for(let[k,a]of A)for(let[l,b]of B){let h=key(plus(kp(k),kp(l)));C.set(h,ca(C.get(h)||cz(),dot(a,b)))}return C}
let J=conv(W,q),rho=conv(W,W),P=(J.get(zero)||cz())[0];if((J.get(zero)||cz())[1]!==0n)throw Error("nonreal P");
let vr=new Map();for(let[k,a]of q)vr.set(k,vs(a,Z));for(let[k,a]of W)vr.set(k,va(vr.get(k)||vz(),vs(a,-P)));
let h=new Map();for(let[k,a]of J)h.set(k,cs(a,Z));for(let[k,a]of rho)h.set(k,ca(h.get(k)||cz(),cs(a,-P)));
let V=Q(norm(vr),D*D*Z**3n),H=Q([...h.values()].reduce((s,a)=>s+cnorm(a),0n),D*D*Z**4n),R=Q(Z+[...rho].filter(([k,a])=>k!==zero).reduce((s,[k,a])=>s+abs(a[0])+abs(a[1]),0n),Z);
return {id:field.id,field_sha:field.field_sha,K:field.K,R:str(R),V:str(V),H:str(H),p:str(Q(P,D*Z))}}
function planEuler(mom,tauString="1/1000000000000"){
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a}
function Q(a,b=1n){if(typeof a==="string"){let p=a.split("/");a=BigInt(p[0]);b=BigInt(p[1]||1)}else{a=BigInt(a);b=BigInt(b)}if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qn=a=>[-a[0],a[1]],qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,max=(a,b)=>cmp(a,b)>0?a:b,str=a=>a[0]+"/"+a[1],ceilDec=(a,d=18)=>((a[0]*10n**BigInt(d)+a[1]-1n)/a[1]).toString(),isqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
let R=Q(mom.R),eps=Q(1,16),a=qa(eps,qd(R,Q(2))),b=qd(R,Q(2)),S2=qa(qm(eps,eps),qm(eps,R)),scale=2n**64n,S=Q(isqrt(S2[0]*scale*scale/S2[1]),scale),qRaw=qd(b,qa(a,S)),qs=2n**48n,q=Q((qRaw[0]*qs+qRaw[1]-1n)/qRaw[1],qs),om=qa(Q(1),qn(q)),V=Q(mom.V),H=Q(mom.H),tau=Q(tauString);
if(cmp(q,Q(1))>=0)throw Error("q bound requires refinement");
function get(m){let p=pow(q,m+1),dl=qd(qm(Q(2),p),qm(Q(m+1),om)),d1=qd(qm(Q(2),p),qm(S,om)),s=qm(qm(Q(2),qa(Q(1),eps)),qm(dl,V)),k=qm(Q(4),qm(dl,V)),d=qm(Q(4),qm(d1,H));return {s,k,d,mx:max(s,max(k,d))}}
let lo=-1,hi=0;while(cmp(get(hi).mx,tau)>0){lo=hi;hi=hi===0?1:2*hi;if(hi>1000000)throw Error("cap unresolved")}
while(hi-lo>1){let mid=Math.floor((lo+hi)/2);if(cmp(get(mid).mx,tau)<=0)hi=mid;else lo=mid;}
let z=get(hi),N=2*mom.K*hi+6*mom.K+1;
return {...mom,Slo:str(S),qhi:str(q),target:tauString,m:hi,N_min_sufficient:N,boundsUp1e18:{Qsp:ceilDec(z.s),QKsp:ceilDec(z.k),directional:ceilDec(z.d)},previousAbove:hi>0?cmp(get(hi-1).mx,tau)>0:null}
}
if(typeof require!=="undefined"&&typeof module!=="undefined"&&require.main===module){let fs=require("fs"),obj=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));console.log(JSON.stringify(obj.fields.map(f=>planEuler(exactEulerMoments(f))),null,2))}
