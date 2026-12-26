// Exact degree8 center with low P coefficients and positive high-time tail majorant.
const fs=require('node:fs'),vm=require('node:vm');let s=fs.readFileSync(process.argv[2],'utf8'),q=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),p8=JSON.parse(fs.readFileSync(process.argv[4],'utf8'));
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};let from=x=>{let [a,b='1']=x.toString().split('/');return[BigInt(a),BigInt(b)]},fmt=(a,b)=>{let z=gcd(a,b);return(a/z)+'/'+(b/z)},sub=(x,y)=>{let [a,b]=from(x),[c,d]=from(y);return fmt(a*d-c*b,b*d)},deriv=x=>x.slice(1).map((v,i)=>{let [a,b]=from(v);return fmt(a*BigInt(i+1),b)});
let P=p8.P_partial.slice(0,9),D=p8.D,H=Array.from({length:Math.max(P.length,D.length)},(_,i)=>sub(P[i]??'0',D[i]??'0'));let poly={P,D,H,Pprime:deriv(P),Dprime:deriv(D),Hprime:deriv(H)};let data={order:8,a:q.a.map(x=>({radius:x.radius,ceil:x.ceil})),r:q.b.map(x=>({n:x.n,radius:x.radius,ceil:x.ceil})),poly};
s=s.replace(/const data=\{.*?\};\nconst A=/s,'const data='+JSON.stringify(data)+';\nconst A=');let a=s.indexOf('// actual signed G(v)='),b=s.indexOf('const Hpp=',a);if(a<0||b<0)throw Error('wrong source');s=s.slice(0,a)+'const signedBounds={};\n'+s.slice(b);
s=s.replace('const quart=conv','const Ptail=conv(Am[2],conv(Am[0],Am[1]));function pTailAt(t,l){return Ptail.reduce((r,v,n)=>n>=9?r.add(v.mul(t.pow(n-l)).mul(l===0?1:l===1?n:n*(n-1))):r,R(0))}\nconst quart=conv');
s=s.replace('const errors={P:epP,D:epD,Pprime:epPp,Dprime:epDp}','const errors={P:epP.add(pTailAt(t1,0)),D:epD,Pprime:epPp.add(pTailAt(t1,1)),Dprime:epDp}');
s=s.replace('[["Psecond",epPpp],["Dsecond",epDpp]]','[["Psecond",epPpp.add(pTailAt(t1,2))],["Dsecond",epDpp]]');
s=s.replace('function expUpper(x,N=36)','function expUpper(x,N=60)');
s=s.replace('const results=[q(3,10),q(4,10),q(5,10)].map(s=>go(s,1,2000,24));','const results=[q(8,10)].map(s=>go(s,1,2000,80));');
let out,c=0;vm.runInNewContext(s,{require:()=>cond=>{c++;if(!cond)throw Error('assert failed')},console:{log:x=>out=JSON.parse(x)}});console.log(JSON.stringify({assertions:c,results:out},null,2));
