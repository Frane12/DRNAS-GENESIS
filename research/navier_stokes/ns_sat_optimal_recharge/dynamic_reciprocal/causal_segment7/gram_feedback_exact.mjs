// Exact local matrix algebra tests, not continuum trajectories.
function gramAudit(){
const m=(a)=>a.map(r=>r.map(BigInt)),add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),neg=a=>sc(a,-1n),sc=(a,s)=>a.map(r=>r.map(x=>s*x)),sub=(a,b)=>add(a,neg(b)),tr=a=>a.reduce((s,r,i)=>s+r[i],0n),t=a=>a[0].map((_,i)=>a.map(r=>r[i])),mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,i)=>s+x*b[i][j],0n))),pair=(a,b)=>tr(mul(t(a),b)),comm=(a,b)=>sub(mul(a,b),mul(b,a)),anti=(a,b)=>add(mul(a,b),mul(b,a)),tf3=a=>a.map((r,i)=>r.map((x,j)=>3n*x-(i===j?tr(a):0n))),zero=m([[0,0,0],[0,0,0],[0,0,0]]),eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])),check=(x,s)=>{if(!x)throw Error(s)};
let count=0,nonzeroRotation=0,positiveRotation=0,negativeRotation=0;
for(let seed=1;seed<=96;seed++){
let n=BigInt(seed);let vals=Array.from({length:9},(_,i)=>(n*BigInt(7+i*19)+BigInt(i*i*11))%19n-9n);
let G=[vals.slice(0,3),vals.slice(3,6),vals.slice(6,9)];G[2][2]=-G[0][0]-G[1][1];
let A=mul(G,t(G)),B=mul(t(G),G),s2=add(G,t(G)),o2=sub(G,t(G)),g2=mul(G,G),v=neg(g2);
let At=add(mul(v,t(G)),mul(G,t(v))),Bt=add(mul(t(v),G),mul(t(G),v));
check(eq(sc(At,2n),neg(add(anti(s2,A),comm(o2,A)))),"left full self");
check(eq(sc(Bt,2n),add(neg(anti(s2,B)),comm(o2,B))),"right full self");
check(tr(A)===tr(B)&&pair(A,A)===pair(B,B),"same singular spectrum");
let A0=tf3(A),B0=tf3(B),D=sub(A0,B0),C=add(A0,B0);
check(pair(C,C)===4n*pair(A0,A0)-pair(D,D),"Gram orientation square");
let ar=neg(comm(o2,A)),br=comm(o2,B);
check(pair(A0,ar)===0n&&pair(B0,br)===0n,"skew individual shape");
let dr=pair(C,add(ar,br));check(dr===-pair(D,sub(ar,br)),"relative rotation exact exchange");
if(dr!==0n)nonzeroRotation++;if(dr>0n)positiveRotation++;if(dr<0n)negativeRotation++;
let K=m([[seed%5,2,3],[2,-seed%7,-4],[3,-4,1]]),pk=neg(K);
let ap=add(mul(pk,t(G)),mul(G,pk)),bp=add(mul(pk,G),mul(t(G),pk));
check(eq(add(ap,bp),neg(anti(K,s2))),"joint pressure contraction");
count++;
}
return {exact_integer_fields:count,nonzero_relative_rotation:nonzeroRotation,positive_relative_rotation:positiveRotation,negative_relative_rotation:negativeRotation,status:"PASS"};
}
console.log(JSON.stringify(gramAudit(),null,2));
