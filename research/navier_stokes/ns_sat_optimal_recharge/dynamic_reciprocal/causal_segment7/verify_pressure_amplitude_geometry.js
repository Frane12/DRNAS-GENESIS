// Replay root certified adaptive source extended by exact pressure amplitude and normalized correlation.
const fs=require('node:fs'),vm=require('node:vm');
let s=fs.readFileSync(process.argv[2],'utf8'),qp=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));
s=s.replace("const Hpp=[bounds.Psecond", 'const QP='+JSON.stringify(qp)+';\n'+
'const qpb=[QP.Qp,QP.Qp_center_derivative].map((p,l)=>{let [lo,hi]=interval(p,t0,t1);let tail=quart.reduce((r,v,n)=>n>=9?r.add(v.mul(t1.pow(n-l)).mul(l?n:1)):r,R(0));let e=(l?errQd:errQ).add(tail);return [lo.sub(e).mul(q(2,3)),hi.add(e).mul(q(2,3))]});\nsignedBounds.W=qpb;\nconst Hpp=[bounds.Psecond');
s=s.replace("const results=[q(3,10),q(4,10),q(5,10)].map(s=>go(s,1,2000,24));","const results=[q(4,10)].map(s=>go(s,1,2000,24));");
let out,c=0;vm.runInNewContext(s,{require:()=>cond=>{c++;if(!cond)throw Error('assert failed')},console:{log:x=>out=JSON.parse(x)}});
const tr=out[0].trace;const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const q=x=>{let [a,b='1']=x.toString().split('/');return [BigInt(a),BigInt(b)]},simp=(a,b)=>{if(b<0n){a=-a;b=-b};let z=gcd(a,b);return[a/z,b/z]},add=(x,y)=>simp(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),mul=(x,y)=>simp(x[0]*y[0],x[1]*y[1]),div=(x,y)=>simp(x[0]*y[1],x[1]*y[0]),neg=x=>[-x[0],x[1]],le=(x,y)=>x[0]*y[1]<=y[0]*x[1],str=x=>x.join('/');
let loW,hiW,loWp,hiWp,margin;let Zmax=q('378497/50000'),Zpmin=q('249/500');
for(let t of tr){let s=t.signed,wl=q(s.W[0].exact[0]),wh=q(s.W[0].exact[1]),wpl=q(s.W[1].exact[0]),wph=q(s.W[1].exact[1]),pl=q(s.aniso_pressure[0].exact[0]),ph=q(s.aniso_pressure[0].exact[1]),pdh=q(s.aniso_pressure[1].exact[1]);if(wl[0]<=0n||wph[0]>=0n||pl[0]<=0n||pdh[0]>=0n)throw Error('required sign failed');
 let z=add(add(neg(pdh),div(mul(pl,Zpmin),Zmax)),div(mul(ph,wpl),mul(q(2),wl)));if(!loW||le(wl,loW))loW=wl;if(!hiW||le(hiW,wh))hiW=wh;if(!loWp||le(wpl,loWp))loWp=wpl;if(!hiWp||le(hiWp,wph))hiWp=wph;if(!margin||le(z,margin))margin=z}
let gammalb=div(margin,mul(Zmax,q(4)));if(!le(hiW,q(16))||!le(q('17/100'),gammalb)||!le(hiWp,q(0)))throw Error('final exact bound failed');
console.log(JSON.stringify({assertions:c,slabs:tr.length,loW:str(loW),hiW:str(hiW),loWp:str(loWp),hiWp:str(hiWp),B_lower:str(margin),gamma_lower:str(gammalb)},null,2));
