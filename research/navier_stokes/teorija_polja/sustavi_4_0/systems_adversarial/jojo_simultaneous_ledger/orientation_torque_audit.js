// Run with node; algebraic exact-integer audit, NOT a PDE simulation.
let seed=20270101;
const n=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed%19-9)};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],mv=(S,w)=>S.map(row=>dot(row,w)),norm=a=>dot(a,a),sym=(tracefree=false)=>{let a=n(),b=n(),c=n(),d=n(),e=n(),f=tracefree?-a-d:n();return [[a,b,c],[b,d,e],[c,e,f]]};let failures=0,rotationDominated=0;
for(let i=0;i<20000;i++){let w=[n(),n(),n()],m=norm(w);if(!m)continue;let S=sym(true),K=sym(),g=[n(),n(),n()],V=[n(),n(),n()],dw=add(mv(S,w),g),J=cross(w,dw),ddw=sub(V,mv(K,w));let Js=cross(w,mv(S,w)),P=dot(w,mv(S,w)),S2=S.reduce((x,row)=>x+norm(row),0n);
if(dot(J,cross(w,mv(K,w)))!==m*dot(dw,mv(K,w))-dot(w,dw)*dot(w,mv(K,w))) failures++;
if(2n*m*m*S2-3n*P*P<4n*norm(Js))failures++;
if(2n*S2<m){rotationDominated++;if(m*m*m-3n*P*P<4n*norm(Js))failures++}
if(cross(w,ddw).some((x,j)=>x!==sub(cross(w,V),cross(w,mv(K,w)))[j]))failures++;
}
console.log({cases:20000,failures,rotationDominated});if(failures) process.exitCode=1;
