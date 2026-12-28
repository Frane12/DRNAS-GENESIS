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

// Exact normalized nonnegative residual polynomial a/V.
let Vr2=norm(vr),aa=conv(vr,vr),zeroA=aa.get(zero)||cz();
if(zeroA[0]!==Vr2 || zeroA[1]!==0n)throw Error("Parseval residual mismatch")
if(Vr2===0n){if([...vr.values()].some(a=>a.some(x=>x[0]||x[1])))throw Error("V=0 but nonzero residual mode");return {id:field.id,field_sha:field.field_sha,V:"0/1",structuralZero:true}}
let dmap=new Map([...rho].filter(([k,a])=>k!==zero&&(a[0]||a[1])).map(([k,a])=>[k,cs(a,16n)]));let dden=17n*Z;
let delta=Q([...dmap.values()].reduce((s,a)=>s+abs(a[0])+abs(a[1]),0n),dden);
if(delta[0]>=delta[1])throw Error("log expansion requires |x|<1")
let pow=Q(1),tol=Q(1n,10n**42n),n=0;
function cmp(a,b){return a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0}
function tail(n){return qd(qm(pow,delta),qm(Q(n+1),qa(Q(1),qn(delta))))}
while(cmp(tail(n),tol)>0){pow=qm(pow,delta);n++;if(n>100)throw Error("cap")}
function convs(A,B){let C=new Map;for(let[k,a]of A)for(let[l,b]of B){let h=key(plus(kp(k),kp(l)));C.set(h,ca(C.get(h)||cz(),cm(a,b)))}return new Map([...C].filter(([k,a])=>a[0]||a[1]))}
function moment(A,B){let s=cz();for(let[k,a]of A){let b=B.get(key(kp(k).map(x=>-x)));if(b)s=ca(s,cm(a,b))}if(s[1])throw Error("nonreal moment");return s[0]}
let power=new Map([[zero,[1n,0n]]]),powerDen=1n,ma=Q(0),mr=Q(0),m0=Q(0);
for(let i=1;i<=n;i++){power=convs(power,dmap);powerDen*=dden;let sg=i%2?1n:-1n;
 ma=qa(ma,Q(sg*moment(aa,power),Vr2*powerDen*BigInt(i)));
 mr=qa(mr,Q(sg*moment(rho,power),Z*powerDen*BigInt(i)));
 m0=qa(m0,Q(sg*(power.get(zero)||cz())[0],powerDen*BigInt(i)));
}
function logBounds(x,m=64){let z=Q(0),p=x,x2=qm(x,x);for(let i=0;i<m;i++){z=qa(z,qd(qm(Q(2),p),Q(2*i+1)));p=qm(p,x2)}let e=qd(qm(Q(2),p),qm(Q(2*m+1),qa(Q(1),qn(x2))));return[z,qa(z,e)]}
let l2=logBounds(Q(1,3)),l17by16=logBounds(Q(1,33)),L=qa(qm(Q(4),l2[0]),l17by16[0]),U17=qa(qm(Q(4),l2[1]),l17by16[1]),eps=Q("1/16"),onePlus=Q("17/16"),err=tail(n);
let sq=qa(ma,qm(eps,m0)),kq=qa(ma,qn(mr)),baseL=qa(qa(qm(onePlus,L),Q(-1)),sq),baseU=qa(qa(qm(onePlus,U17),Q(-1)),sq),qerr=qm(onePlus,err),kerr=qm(Q(2),err);
let ql=qm(V,qa(baseL,qn(qerr))),qu=qm(V,qa(baseU,qerr)),kl=qm(V,qa(kq,qn(kerr))),ku=qm(V,qa(kq,kerr));
function sign(l,u){return l[0]>0n?"POSITIVE":u[0]<0n?"NEGATIVE":l[0]===0n&&u[0]===0n?"EXACT_ZERO":"UNRESOLVED"}
return {id:field.id,field_sha:field.field_sha,K:field.K,p:str(Q(P,D*Z)),V:str(V),structuralZero:false,normalized_a_mean:str(Q(zeroA[0],Vr2)),residual_integer_scale:str(Q(1,D*D*Z)),residual_nonzero_coefficients:[...vr].filter(([k,a])=>a.some(c=>c[0]||c[1])).map(([k,a])=>[k,a.map(c=>c.map(x=>x.toString()))]),delta:str(delta),degree:n,tail:str(err),normalized_moments:{a_log_remainder:str(ma),rho_log_remainder:str(mr),log_remainder:str(m0)},Qsp:[str(ql),str(qu)],QKsp:[str(kl),str(ku)],signs:{Qsp:sign(ql,qu),QKsp:sign(kl,ku)}}}


function exactResidualReport(shard, oldMoments, comparisonRaw){
 const crypto=require("crypto"),sha=s=>crypto.createHash("sha256").update(s).digest("hex");
 if(shard.sha!=="7cf6d1ebc1728d7696f3edf7049c0392162970b61f00a53f51e92467929eeb17"||shard.fields.length!==64)throw Error("frozen shard");
 if(sha(JSON.stringify(shard.fields.map(g=>[g.id,g.field_sha])))!==shard.sha)throw Error("shard digest");
 for(let g of shard.fields)if(sha(JSON.stringify(g.exact_modes))!==g.field_sha)throw Error("field digest "+g.id);
 let rows=shard.fields.map(exactEulerMoments);
 if(rows.some((r,i)=>r.V!==oldMoments.rows[i].V||r.p!==oldMoments.rows[i].p||r.field_sha!==oldMoments.rows[i].field_sha))throw Error("exact older planner mismatch");
 function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a}
 function Q(a,b=1n){if(typeof a==="string"){let p=a.split("/");if(p.length===2){a=BigInt(p[0]);b=BigInt(p[1]);}else{let n=a.match(/^([+-]?)(\d*)(?:\.(\d*))?(?:e([+-]?\d+))?$/i);if(!n||(!n[2]&&!n[3]))throw Error("decimal "+a);let e=Number(n[4]||0)-(n[3]||"").length;a=BigInt((n[1]||"")+(n[2]||"0")+(n[3]||""));b=1n;if(e>=0)a*=10n**BigInt(e);else b=10n**BigInt(-e)}}else{a=BigInt(a);b=BigInt(b)}if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
 const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qn=a=>[-a[0],a[1]],qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),str=a=>a[0]+"/"+a[1],cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
 // Preserve original decimal spelling, not a binary floating interpretation.
 let comparison=JSON.parse(comparisonRaw.replace(/"(?:[^"\\]|\\.)*"|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?/g,m=>m[0]==='"'?m:JSON.stringify(m)));
 let compare=[];for(let row of comparison.mismatch.filter(r=>r.id.includes("near_helical"))){let x=rows.find(r=>r.id===row.id&&r.field_sha===row.field_sha);if(!x)throw Error("id/hash");let y=row.actual_empirical_intervals["Qsp.centered_stretching_variance"],r=x.Qsp.map(a=>Q(a)),z={id:row.id,nu:row.nu};for(let k of ["reference","direct"]){let t=[Q(y[k].lower),Q(y[k].upper)];z[k]=cmp(r[0],t[1])>0||cmp(r[1],t[0])<0?"DISJOINT":cmp(r[0],t[0])>=0&&cmp(r[1],t[1])<=0?"CONTAINS_EXACT_INTERVAL":"INTERSECTS";z[k+"_original_decimal_bounds"]=[y[k].lower,y[k].upper]}compare.push(z)}
 let mutations=[],counts={};for(let i=0;i<rows.length;i++){let x=rows[i],d=Q(shard.fields[i].meta.stealth_delta);if(x.structuralZero||x.signs.Qsp!=="POSITIVE"||x.signs.QKsp!=="NEGATIVE")throw Error("mutation conditions");for(let leaf of ["Qsp","QKsp"]){let [l,u]=x[leaf].map(a=>Q(a)),cap=leaf==="Qsp"?u:qn(l);let den=qa(qm(Q(211),qm(d,d)),cap),change=qm(Q(2),den);for(let nu of ["1/100","1/10000","1/1000000","1/100000000"]){let v=Q(nu),ratio=qd(qm(Q(2),qm(v,v)),den);let a={id:x.id,leaf,nu,delta:str(d),scalar_abs_pass:cmp(change,Q("1/10000000000"))<0,strict_sign_detected:true,tiers:[1000000n,1000000000n,1000000000000n].map(n=>cmp(ratio,Q(n))>=0)};mutations.push(a);let k=leaf+" "+nu,w=counts[k]??={n:0,stealth:0,tiers:[0,0,0]};w.n++;w.stealth+=a.scalar_abs_pass?1:0;a.tiers.forEach((b,j)=>w.tiers[j]+=b?1:0)}}}
 return {rows,compare,mutations,counts};
}
if(typeof require!=="undefined"&&typeof module!=="undefined"&&require.main===module){
 let fs=require("fs"),path=require("path"),r=exactResidualReport(JSON.parse(fs.readFileSync(process.argv[2],"utf8")),JSON.parse(fs.readFileSync(process.argv[3],"utf8")),fs.readFileSync(process.argv[4],"utf8")),out=process.argv[5]||".";
 fs.mkdirSync(out,{recursive:true});for(let i=0;i<8;i++)fs.writeFileSync(path.join(out,"near_helical_exact_residual_"+i+".json"),JSON.stringify({scope:"exact Fourier moments with rational log tail",rows:r.rows.slice(i*8,(i+1)*8)},null,2)+"\n");
 fs.writeFileSync(path.join(out,"near_helical_exact_residual_mutations.json"),JSON.stringify({compare:r.compare,mutations:r.mutations,counts:r.counts},null,2)+"\n");
}
