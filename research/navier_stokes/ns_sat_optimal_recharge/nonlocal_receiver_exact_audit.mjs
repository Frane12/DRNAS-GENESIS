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
 const c=V([1+n%4,2,-1]),p=V([100+n,51,17]),r=vs(c,p),U=cp(p,V([2,5,n+1])),Vv=cp(r,V([3,n+2,1]));
 const a=n%3===0?V([2,1,1]):n%3===1?V([30+n,13,-21]):V([151+n,-200,24]),b=sm(q(-1),va(c,a)),k=[a,b,c],u=k.map((x,i)=>cp(x,V([1+i,4-i,n+2])));
 const raw=va(sm(dot(r,U),Vv),sm(dot(p,Vv),U)),receiving=va(sm(dot(c,U),Vv),sm(dot(c,Vv),U));
 if(!vs(raw,receiving).every(x=>x[0]===0n))throw Error("receiving identity");
 let ordered=q(0),paired=q(0);
 for(const [i,j,l] of perms)ordered=add(ordered,mul(norm(k[l]),mul(dot(k[j],u[i]),dot(u[j],u[l]))));
 for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;paired=add(paired,mul(sub(norm(k[l]),norm(k[j])),mul(dot(k[j],u[i]),dot(u[j],u[l]))));}
 const A=norm(cp(k[0],k[1]));if(sub(A,norm(cp(k[1],k[2])))[0]!==0n||sub(A,norm(cp(k[2],k[0])))[0]!==0n||sub(ordered,paired)[0]!==0n)throw Error("parent paired mismatch");
 let rhs=q(36);for(const x of k)rhs=mul(rhs,norm(x));for(const x of u)rhs=mul(rhs,norm(x));
 if(sub(rhs,mul(paired,paired))[0]<0n)throw Error("outer bound failed");
 if(sub(mul(q(4),mul(norm(c),mul(norm(U),norm(Vv)))),norm(proj(c,receiving)))[0]<0n)throw Error("inner bound failed");
 results.push({case:n,exactParent:"0",exactReceiver:"0",positiveParentBound:true,positiveInnerBound:true,nonzero:paired[0]!==0n});
}
console.log(JSON.stringify(results,null,2));