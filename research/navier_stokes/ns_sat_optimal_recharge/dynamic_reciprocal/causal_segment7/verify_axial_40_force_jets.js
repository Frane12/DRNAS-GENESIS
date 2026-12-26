const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const calc=(function(){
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
 const N0=conv(u,u),u1=projected(N0,u),N1=addVec(conv(u1,u),conv(u,u1)),u2=projected(N1,u1),N2=addVec(addVec(conv(u2,u),conv(u,u2)),addVec(conv(u1,u1),conv(u1,u1))),u3=projected(N2,u2);
 const p0=pressure(u,u),p1=addSc(pressure(u1,u),pressure(u,u1)),p2=addSc(addSc(pressure(u2,u),pressure(u,u2)),pressure(u1,u1),2);
 function checkPoisson(N,p){for(let key of new Set([...N.keys(),...p.keys()])){let k=kread(key),a=mul(I,dot(k,N.get(key)||[Z,Z,Z])),b=scl(p.get(key)||Z,-k2(k));if(a.some((x,i)=>x.sub(b[i]).n!==0n))throw Error("Poisson divergence mismatch")}}
 checkPoisson(N0,p0);checkPoisson(N1,p1);checkPoisson(N2,p2);
 const ph=[one,I,[q(-1),q(0)],[q(0),q(-1)]],pha=(k,j)=>ph[((k*j)%4+4)%4];
 function evalSc(A,pos,d,lap=0,vec=false){let total=Z;for(let [key,v] of A){let k=kread(key),z=vec?v[0]:v,fac=pha(k[0],pos);for(let i=0;i<d;i++)fac=mul(fac,scl(I,k[0]));if(lap)fac=scl(fac,(-k2(k))**lap);total=add(total,mul(z,fac))}if(total[1].n!==0n)throw Error("not real");return total[0]}
 function end(pos){let r=evalSc(u,pos,0,0,true),force=(n,d,type)=>type==="p"?evalSc([p0,p1,p2][n],pos,d+1).neg():evalSc([u,u1,u2][n],pos,d,1,true).mul(nu);
 let a=force(0,0,"p").add(force(0,0,"v")),out={r,a};
 for(let typ of ["p","v"]){let z=force(0,0,typ),j=force(1,0,typ).add(r.mul(force(0,1,typ))),k=force(2,0,typ).add(r.mul(2).mul(force(1,1,typ))).add(r.mul(r).mul(force(0,2,typ))).add(a.mul(force(0,1,typ)));out[typ]={a:z,j,k}}
 out.j=out.p.j.add(out.v.j);out.k=out.p.k.add(out.v.k);
 let d=(n,k)=>evalSc([u,u1,u2,u3][n],pos,k,0,true);
 let aa=d(1,0).add(r.mul(d(0,1))),jj=d(2,0).add(r.mul(2).mul(d(1,1))).add(r.mul(r).mul(d(0,2))).add(a.mul(d(0,1)));
 let kk=d(3,0).add(r.mul(3).mul(d(2,1))).add(r.mul(r).mul(3).mul(d(1,2))).add(r.mul(r).mul(r).mul(d(0,3))).add(a.mul(3).mul(d(1,1))).add(r.mul(a).mul(3).mul(d(0,2))).add(out.j.mul(d(0,1)));
 if(aa.sub(a).n||jj.sub(out.j).n||kk.sub(out.k).n)throw Error("material velocity recurrence mismatch");
 return out}
 let U=end(1),V=end(0),Qd=U.r.sub(V.r),F=U.a.sub(V.a),J=U.j.sub(V.j);
 const delta=(fn)=>fn(U).sub(fn(V));
 function hh(s,soft){if(!soft)return [s.mul(s),s.mul(2),q(2),q(0)];let z=s.add(1),inv=q(1).div(z);return [s.mul(s).sub(s).add(1).sub(inv),s.mul(2).sub(1).add(inv.mul(inv)),q(2).sub(inv.mul(inv).mul(inv).mul(2)),inv.mul(inv).mul(inv).mul(inv).mul(6)]}
 function calcB(soft){let H=delta(o=>hh(o.r,soft)[0]),Hp=delta(o=>hh(o.r,soft)[1].mul(o.a)),Hpp=delta(o=>hh(o.r,soft)[2].mul(o.a).mul(o.a).add(hh(o.r,soft)[1].mul(o.j))),B=K.mul(H).mul(Qd),Bp=K.mul(Hp.mul(Qd).add(H.mul(F))),Bpp=K.mul(Hpp.mul(Qd).add(Hp.mul(F).mul(2)).add(H.mul(J)));let parts={},decomp={};
 for(let g of ["p","v"]){let C=delta(o=>hh(o.r,soft)[1].mul(o[g].a)),Cp=delta(o=>hh(o.r,soft)[2].mul(o.a).mul(o[g].a).add(hh(o.r,soft)[1].mul(o[g].j))),Cpp=delta(o=>hh(o.r,soft)[3].mul(o.a).mul(o.a).mul(o[g].a).add(hh(o.r,soft)[2].mul(o.j).mul(o[g].a)).add(hh(o.r,soft)[2].mul(2).mul(o.a).mul(o[g].j)).add(hh(o.r,soft)[1].mul(o[g].k)));
 let ag=delta(o=>o[g].a),jg=delta(o=>o[g].j),kg=delta(o=>o[g].k);
 parts[g]=[K.mul(C.mul(Qd).add(H.mul(ag))),K.mul(Cp.mul(Qd).add(C.mul(F)).add(Hp.mul(ag)).add(H.mul(jg))),K.mul(Cpp.mul(Qd).add(Cp.mul(F).mul(2)).add(C.mul(J)).add(Hpp.mul(ag)).add(Hp.mul(jg).mul(2)).add(H.mul(kg)))];
 let terms={
 endpoint_amplitude_convexity:Qd.mul(delta(o=>hh(o.r,soft)[3].mul(o.a).mul(o.a).mul(o[g].a))),
 endpoint_amplitude_accel:Qd.mul(delta(o=>hh(o.r,soft)[2].mul(o.j).mul(o[g].a))),
 endpoint_force_jerk_amplitude:Qd.mul(delta(o=>hh(o.r,soft)[2].mul(o.a).mul(o[g].j))).mul(2),
 endpoint_force_snap:Qd.mul(delta(o=>hh(o.r,soft)[1].mul(o[g].k))),
 relative_accel_amplitude:F.mul(delta(o=>hh(o.r,soft)[2].mul(o.a).mul(o[g].a))).mul(2),
 relative_accel_jerk:F.mul(delta(o=>hh(o.r,soft)[1].mul(o[g].j))).mul(2),
 relative_jerk:C.mul(J),
 velocity_stock_convexity:ag.mul(delta(o=>hh(o.r,soft)[2].mul(o.a).mul(o.a))),
 velocity_stock_accel:ag.mul(delta(o=>hh(o.r,soft)[1].mul(o.j))),
 relative_force_jerk:Hp.mul(jg).mul(2),
 relative_force_snap:H.mul(kg)};
 terms=Object.fromEntries(Object.entries(terms).map(([k,v])=>[k,K.mul(v)]));
 if(Object.values(terms).reduce((a,b)=>a.add(b),q(0)).sub(parts[g][2]).n!==0n)throw Error("decomp mismatch");
 decomp[g]=terms;
 }
 if(parts.p[0].add(parts.v[0]).sub(Bp).n||parts.p[1].add(parts.v[1]).sub(Bpp).n)throw Error("B split");
 let R0={4:Qd.mul(B).mul(-48)},R1={4:F.mul(B).add(Qd.mul(Bp)).mul(-48),5:Qd.mul(Qd).mul(B).mul(384)},
 R2={4:J.mul(B).add(F.mul(Bp).mul(2)).add(Qd.mul(Bpp)).mul(-48),5:Qd.mul(F).mul(B).mul(1152).add(Qd.mul(Qd).mul(Bp).mul(768)),6:Qd.mul(Qd).mul(Qd).mul(B).mul(-3840)};
 let raw={R0,R1,R2};for(let g of ["p","v"]){let [b,bp,bpp]=parts[g];raw[g+"0"]={3:b.mul(8)};raw[g+"1"]={3:bp.mul(8),4:Qd.mul(b).mul(-48)};raw[g+"2"]={3:bpp.mul(8),4:Qd.mul(bp).mul(-96).add(F.mul(b).mul(-48)),5:Qd.mul(Qd).mul(b).mul(384)}}
 let plus=(...p)=>{let o={};for(let z of p)for(let [j,v] of Object.entries(z))o[j]=(o[j]||q(0)).add(v);return o};
 raw.Sprime=plus(raw.R0,raw.p0,raw.v0);raw.Ssecond=plus(raw.R1,raw.p1,raw.v1);raw.Sthird=plus(raw.R2,raw.p2,raw.v2);
 let weighted={};for(let g of ['p','v']){let [b,bp,bpp]=parts[g];weighted[g]={...Object.fromEntries(Object.entries(decomp[g]).map(([k,v])=>[k,{3:v.mul(8)}])),radius_mixed:{4:Qd.mul(bp).mul(-96)},radius_accel:{4:F.mul(b).mul(-48)},radius_curvature:{5:Qd.mul(Qd).mul(b).mul(384)}};let check=plus(...Object.values(weighted[g]));for(let n of Object.keys(raw[g+'2']))if(check[n].sub(raw[g+'2'][n]).n!==0n)throw Error('weighted decomposition mismatch')}
 return {B,Bp,Bpp,parts,raw,decomp,weighted}}
 let full=calcB(false),soft=calcB(true);
 let port=x=>x instanceof Q?x.str():Array.isArray(x)?x.map(port):typeof x==="object"?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,port(v)])):x;
 return port({abc,h,nu,support:{u:u.size,u1:u1.size,u2:u2.size,u3:u3.size,p:p0.size,p1:p1.size,p2:p2.size},U,V,q:Qd,qprime:F,qsecond:J,full,soft});
}
return calc;
})();
const signs=(function(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);
const q=(a,b=1)=>new Q(a,b),Z=[q(0),q(0)],I=[q(0),q(1)],one=[q(1),q(0)],add=(a,b)=>[a[0].add(b[0]),a[1].add(b[1])],mul=(a,b)=>[a[0].mul(b[0]).sub(a[1].mul(b[1])),a[0].mul(b[1]).add(a[1].mul(b[0]))],scl=(a,b)=>a.map(x=>x.mul(b)),sum=a=>a.reduce(add,Z),dot=(k,U)=>sum(k.map((j,i)=>scl(U[i],j))),rdot=(a,b)=>a[0].mul(b[0]).add(a[1].mul(b[1])),ndot=(U,V)=>U.reduce((s,u,i)=>s.add(rdot(u,V[i])),q(0));


const parse=s=>{let [a,b]=s.split('/');return new Q(a,b??1)};
const cmp=(a,b)=>a.sub(b).n;
const pow=(a,n)=>{let r=q(1);for(let i=0;i<n;i++)r=r.mul(a);return r};
function atanBounds(x,n){let s=q(0);for(let i=0;i<n;i++)s=s.add(pow(x,2*i+1).div(2*i+1).mul(i%2?-1:1));let y=s.add(pow(x,2*n+1).div(2*n+1).mul(n%2?-1:1));return cmp(s,y)<0?[s,y]:[y,s]}
let a=atanBounds(q(1,5),40),b=atanBounds(q(1,239),20);
let pilo=a[0].mul(16).sub(b[1].mul(4)),pihi=a[1].mul(16).sub(b[0].mul(4));let xl=q(1).div(pihi),xh=q(1).div(pilo);
let num=x=>{let s=x.n<0n?-1:1,n=x.n<0n?-x.n:x.n;return s*Number(n*1000000n/x.d)/1e6;};
function interval(p){let lo=q(0),hi=q(0);for(let [n,v] of Object.entries(p)){let c=parse(v),a=c.mul(pow(xl,Number(n))),b=c.mul(pow(xh,Number(n)));if(cmp(a,b)>0)[a,b]=[b,a];lo=lo.add(a);hi=hi.add(b)}return {preview:[num(lo),num(hi)],sign:lo.n>0n?"+":hi.n<0n?"-":lo.n===0n&&hi.n===0n?"0":"?"}}
return function(d){let out={};for(let k of ['full','soft']){let z=d[k];out[k]={raw:Object.fromEntries(Object.entries(z.raw).map(([m,p])=>[m,interval(p)])),weighted:Object.fromEntries(Object.entries(z.weighted).map(([g,parts])=>[g,Object.fromEntries(Object.entries(parts).map(([name,p])=>[name,interval(p)]))]))}}return out};})();
const catalog=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),shard=Number(process.argv[3]),out=process.argv[4];
assert.equal(catalog.length,1429);assert(shard>=0&&shard<4);const signOf=x=>{let n=BigInt(x.split('/')[0]);return n>0n?1:n<0n?-1:0};const qualifying=catalog.filter(x=>signOf(x.H)>0&&signOf(x.q)<0&&signOf(x.qp)<0&&signOf(x.db_num_lo)>0&&["Bp","Bprime","Bnu"].every(k=>signOf(x.full[k])>0&&signOf(x.soft[k])>0));assert.equal(qualifying.length,40);
function same(a,b){let [n,d]=a.split('/'),[m,e]=b.split('/');return BigInt(n)*BigInt(e??1)===BigInt(m)*BigInt(d??1)}
const rows=[];fs.mkdirSync(out,{recursive:true});
for(let [i,x] of qualifying.entries()){if(i%4!==shard)continue;let d=calc(x.abc,x.h);for(let k of ['full','soft']){assert(same(d[k].B,x[k].B)&&same(d[k].Bp,x[k].Bprime)&&same(d[k].parts.p[0],x[k].Bp)&&same(d[k].parts.v[0],x[k].Bnu));}assert(same(d.qprime,x.qd));let s=signs(d);rows.push({index:i,source:x,data:d,signs:s});console.log('ROW',JSON.stringify({index:i,abc:x.abc,h:x.h,support:d.support,full:Object.fromEntries(Object.entries(s.full.raw).map(([k,v])=>[k,v.sign])),soft:Object.fromEntries(Object.entries(s.soft.raw).map(([k,v])=>[k,v.sign]))}));fs.writeFileSync(path.join(out,'rows.json'),JSON.stringify(rows,null,2));}
assert.equal(rows.length,10);console.log('DONE',JSON.stringify({shard,rows:rows.length}));