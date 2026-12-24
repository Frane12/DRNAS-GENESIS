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
 const a=V([17+n,3,1]),b=n%3===0?sm(q(-2),a):n%3===1?va(sm(q(-1),a),V([0,1,0])):V([5,-11-n,2]),c=sm(q(-1),va(a,b)),k=[a,b,c],u=k.map((x,i)=>cp(x,V([1+i,4-i,n+2])));
 let ordered=q(0),paired=q(0);
 for(const [i,j,l] of perms)ordered=add(ordered,mul(norm(k[l]),mul(dot(k[j],u[i]),dot(u[j],u[l]))));
 for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;paired=add(paired,mul(sub(norm(k[l]),norm(k[j])),mul(dot(k[j],u[i]),dot(u[j],u[l]))));}
 if(sub(ordered,paired)[0]!==0n)throw Error("outer pair mismatch");
 const p=k[0],r=k[1],out=va(p,r),U=u[0],Vv=u[1];
 // Direct Lamb inner pair = - convective pair + pure gradient term.
 // i factors stripped; U×(r×Vv)+Vv×(p×U)=out*(U·Vv) - [(U·r)Vv+(Vv·p)U].
 const lamb=va(cp(U,cp(r,Vv)),cp(Vv,cp(p,U))),conv=va(sm(dot(r,U),Vv),sm(dot(p,Vv),U));
 if(!vs(proj(out,lamb),sm(q(-1),proj(out,conv))).every(x=>x[0]===0n))throw Error("pressure projection mismatch");
 results.push({case:n,collinear:n%3===0,outerResidual:"0",innerProjectedResidual:"0",outerZero:ordered[0]===0n,innerZero:proj(out,lamb).every(x=>x[0]===0n)});
}
console.log(JSON.stringify(results,null,2));