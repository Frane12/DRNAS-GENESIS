// Exact finite Fourier identity audit (integer and Gaussian-integer arithmetic).
function audit(){
const I=1n,Z=0n; const add=(a,b)=>a.map((v,i)=>v+b[i]), sc=(a,c)=>a.map(v=>v*c), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n), cross=(a,b)=>a.map((v,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]), out=(a,b)=>a.map(v=>b.map(w=>v*w)), mAdd=(a,b)=>a.map((v,i)=>add(v,b[i])), mSc=(a,c)=>a.map(v=>sc(v,c)), mMul=(a,b)=>a.map(v=>b[0].map((_,j)=>v.reduce((s,x,i)=>s+x*b[i][j],0n))), trp=(a)=>a[0].map((v,j)=>a.map(row=>row[j])), tf3=(a)=>{const t=a.reduce((s,v,i)=>s+v[i],0n);return a.map((v,i)=>v.map((x,j)=>3n*x-(i===j?t:0n)))}, eq=(a,b)=>JSON.stringify(a,(_,v)=>typeof v==="bigint"?v.toString():v)===JSON.stringify(b,(_,v)=>typeof v==="bigint"?v.toString():v), check=(x,s)=>{if(!x)throw Error(s)}, symOut=(a,b)=>mAdd(out(a,b),out(b,a));
let tested=0,collinear=0,nonzeroGram=0,pressureCount=0;
const dirs=[[1,0,0],[0,1,0],[0,0,1],[3,4,0],[4,0,3],[0,3,4],[1,2,3],[-1,2,1],[-3,-4,0]].map(a=>a.map(BigInt));
for(const p of dirs)for(const q of dirs){
const a=cross(p,[2n,3n,5n]),b=cross(q,[7n,-2n,3n]),S=mAdd(out(a,p),out(p,a)),T=mAdd(out(b,q),out(q,b)),G=out(a,p),H=out(b,q),O=mAdd(G,mSc(trp(G),-1n)),V=mAdd(H,mSc(trp(H),-1n));
const C=mAdd(mSc(symOut(a,q),dot(p,b)),mSc(symOut(p,b),dot(q,a)));
const U=mAdd(mSc(symOut(a,b),dot(p,q)),mSc(symOut(p,q),dot(a,b)));
const S2=mAdd(mMul(S,T),mMul(T,S)),O2=mAdd(mMul(O,V),mMul(V,O));
check(eq(S2,mAdd(C,U)),"S2= cross+Gram");
check(eq(mAdd(S2,O2),mSc(C,2n)),"material strain part");
check(eq(mAdd(S2,mSc(O2,-1n)),mSc(U,2n)),"Gram part");
const directGram=mAdd(mAdd(mMul(G,trp(H)),mMul(H,trp(G))),mAdd(mMul(trp(G),H),mMul(trp(H),G)));
check(eq(U,directGram),"Gram");
const k=add(p,q),k2=dot(k,k),pr=-dot(p,b)*dot(q,a);
if(k2!==0n){const Kscaled=out(k,k).map((r,i)=>r.map((v,j)=>pr*(-3n*v+(i===j?k2:0n))));check(Kscaled[0][0]+Kscaled[1][1]+Kscaled[2][2]===0n,"K0 trace");pressureCount++;}
if(dot(cross(p,q),cross(p,q))===0n){collinear++;check(eq(C,[[Z,Z,Z],[Z,Z,Z],[Z,Z,Z]]),"collinear C");if(!eq(tf3(U),[[Z,Z,Z],[Z,Z,Z],[Z,Z,Z]]))nonzeroGram++;}
tested++;
}
// Integer complex helical birth tests. Scaled eigenvector |p| v + σ i p×v.
const cadd=(a,b)=>[a[0]+b[0],a[1]+b[1]], cmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], csc=(a,s)=>[a[0]*s,a[1]*s], Cx=x=>[x,0n], im=[0n,1n], negim=[0n,-1n], cvadd=(a,b)=>a.map((v,i)=>cadd(v,b[i])), cvsc=(a,c)=>a.map(v=>cmul(v,c)), cdot=(a,b)=>a.reduce((s,v,i)=>cadd(s,cmul(v,b[i])),[0n,0n]), ccross=(a,b)=>a.map((v,i)=>cadd(cmul(a[(i+1)%3],b[(i+2)%3]),csc(cmul(a[(i+2)%3],b[(i+1)%3]),-1n)));
const hd=[[1,0,0,1],[-1,0,0,1],[0,1,0,1],[0,0,1,1],[3,4,0,5],[4,0,3,5],[-3,-4,0,5],[0,3,4,5]].map(a=>a.map(BigInt));
const helic=(p,r,s,v)=>{let a=cross(p,v),b=cross(p,a);return a.map((x,i)=>[r*x,s*b[i]])};
const projNum=(k,z)=>{let k2=dot(k,k),K=k.map(Cx),d=cdot(K,z);return cvadd(cvsc(z,Cx(k2)),cvsc(K,csc(d,-1n)))};
let hel=0,zeroBirth=0;
for(const pp of hd)for(const qq of hd)for(const s of [-1n,1n])for(const t of [-1n,1n]){
let p=pp.slice(0,3),q=qq.slice(0,3),k=add(p,q);if(dot(k,k)===0n)continue;let a=helic(p,pp[3],s,[2n,3n,5n]),b=helic(q,qq[3],t,[7n,-2n,3n]),alpha=s*pp[3],beta=t*qq[3],pc=p.map(Cx),qc=q.map(Cx);
check(eq(cvsc(ccross(pc,a),im),cvsc(a,Cx(alpha))),"curl eigen p");
check(eq(cvsc(ccross(qc,b),im),cvsc(b,Cx(beta))),"curl eigen q");
const lamb=projNum(k,cvsc(ccross(a,b),Cx(beta-alpha)));
const conv=projNum(k,cvsc(cvadd(cvsc(b,cdot(qc,a)),cvsc(a,cdot(pc,b))),negim));
check(eq(lamb,conv),"projected Lamb/convection identity");
if(lamb.every(v=>v[0]===0n&&v[1]===0n))zeroBirth++;
hel++;
}
return {real_pair_checks:tested,collinear_pairs:collinear,collinear_nonzero_tracefree_gram:nonzeroGram,pressure_trace_checks:pressureCount,complex_helical_pair_checks:hel,zero_projected_birth:zeroBirth,status:"PASS"};
}
console.log(JSON.stringify(audit(),null,2));
