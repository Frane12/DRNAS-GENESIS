// Exact arithmetic unit audit of the quartic low-advector cancellation.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]);
const V=x=>x.map(n=>q(n)),va=(a,b)=>a.map((x,i)=>add(x,b[i])),vs=(a,b)=>a.map((x,i)=>sub(x,b[i])),sm=(a,b)=>b.map(x=>mul(a,x)),dot=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),q(0)),norm=a=>dot(a,a);
const cp=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const proj=(k,u)=>vs(u,sm(div(dot(k,u),norm(k)),k));
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function g(k,u){const raw=perms.reduce((s,[a,b,c])=>add(s,mul(norm(k[c]),mul(dot(k[b],u[a]),dot(u[b],u[c])))),q(0));return div(raw,mul(q(6),k.reduce((s,x)=>add(s,norm(x)),q(0))));}
const replace=(a,i,x)=>a.map((v,j)=>j===i?x:v);

const results=[];
for(let n=1;n<=24;n++){
 const l=V([1,2,-1]), v=cp(l,V([3,1,n+1])), a=n%3===0?V([-1,-2,2]):n%3===1?V([2,0,1]):V([13+n,5,4]),b=V([-27,31+n,-23]),c=sm(q(-1),va(l,va(a,b))), k=[a,b,c],u=k.map((x,i)=>cp(x,V([i+1,2*n+i,3-i])));
 const rho=n%3===2?[q(0),q(0),q(0)]:[n%2===0?q(1):q(1,2),q(0),q(0)];
 const h=rho.map(x=>sub(q(1),x)),common=g(k,u);
 let direct=q(0),remainder=q(0),sweep=q(0),boundary=q(0),projection=q(0),strain=q(0);
 for(let i=0;i<3;i++){
  const out=va(k[i],l),kk=replace(k,i,out),adv=dot(v,k[i]),shear=dot(u[i],l),projected=proj(out,u[i]);
  const full=proj(out,va(sm(adv,u[i]),sm(shear,v)));
  direct=add(direct,mul(h[i],g(kk,replace(u,i,full))));
  sweep=add(sweep,mul(h[i],mul(adv,common)));
  boundary=sub(boundary,mul(rho[i],mul(adv,common)));
  remainder=add(remainder,mul(h[i],mul(adv,sub(g(kk,u),common))));
  projection=add(projection,mul(h[i],mul(adv,g(kk,replace(u,i,vs(projected,u[i]))))));
  strain=add(strain,mul(h[i],mul(shear,g(kk,replace(u,i,proj(out,v))))));
 }
 if(sub(sweep,boundary)[0]!==0n||sub(direct,add(boundary,add(remainder,add(projection,strain))))[0]!==0n)throw Error("cancellation failed");
 results.push({case:n,cutoffBoundaryNonzero:boundary[0]!==0n,commonMinusBoundary:"0",residual:"0",projection:projection[0]!==0n,strain:strain[0]!==0n,nonzeroDirect:direct[0]!==0n});
}
console.log(JSON.stringify(results,null,2));