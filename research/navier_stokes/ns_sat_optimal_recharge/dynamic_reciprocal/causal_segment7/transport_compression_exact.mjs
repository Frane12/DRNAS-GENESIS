// Exact local material-compression polynomial checks; not continuum trajectories.
function audit(){
const tr=a=>a.reduce((s,r,i)=>s+r[i],0n),adj=a=>a[0].map((_,i)=>a.map(r=>r[i])),sc=(a,c)=>a.map(r=>r.map(x=>x*c)),add=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j])),neg=a=>sc(a,-1n),mm=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,v,i)=>s+v*b[i][j],0n))),mv=(a,y)=>a.map(r=>r.reduce((s,x,i)=>s+x*y[i],0n)),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n),quad=(a,y)=>dot(y,mv(a,y)),norm2=a=>dot(a,a);let pos=0,negc=0;
for(let seed=1;seed<=96;seed++){
let G=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>BigInt(((seed*(7+i*19+j*11)+i*i*13+j*j*7)%23)-11)));G[2][2]=-G[0][0]-G[1][1];let K=[[3n,1n,-2n],[1n,4n,1n],[-2n,1n,-7n]],S2=add(G,adj(G)),O2=add(G,neg(adj(G))),Y=[BigInt(seed%5+1),BigInt(seed%7-3),BigInt(seed%9-4)];let fourDS=neg(add(add(mm(S2,S2),mm(O2,O2)),sc(K,4n))); // 4 material strain source
const lhs=quad(fourDS,Y)-4n*dot(mv(S2,Y),mv(adj(G),Y));
const rhs=4n*norm2(mv(G,Y))-4n*norm2(mv(S2,Y))-4n*quad(K,Y);
if(lhs!==rhs)throw Error('compression polynomial mismatch');
let C=quad(S2,Y);if(C>0n)pos++;if(C<0n)negc++;
}
return {integer_matrix_checks:96,positive_compression_pairing:pos,negative_compression_pairing:negc,passed:true};
}
console.log(JSON.stringify(audit(),null,2));
