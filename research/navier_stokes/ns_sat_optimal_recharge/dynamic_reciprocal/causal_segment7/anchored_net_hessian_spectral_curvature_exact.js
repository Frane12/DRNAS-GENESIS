// Exact independent 2x2 negative-part matrix curvature regression (BigInt rational).
// Run: node anchored_net_hessian_spectral_curvature_exact.js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n}
function R(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fmt=a=>a[0]+'/'+a[1];
const assert=(x,msg)=>{if(!x)throw Error(msg)};
const f=x=>x<0n?R(-x):R(0), fp=x=>x<0n?R(-1):R(0);
const first=(x,y)=>x===y?fp(x):div(sub(f(y),f(x)),R(y-x));
// Symmetric second divided difference; sorted equal cases handled exactly.
function second(...vals){const [x,y,z]=vals.sort((a,b)=>a<b?-1:a>b?1:0);if(x===z)return R(0);return div(sub(first(y,z),first(x,y)),R(z-x))}
const lam=[-1n,1n],N=[[R(1),R(1,2)],[R(1,2),R(1)]],v=[R(1),R(-1)];
let D2=Array.from({length:2},()=>[R(0),R(0)]);
for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++){
 D2[i][j]=add(D2[i][j],mul(R(2),mul(second(lam[i],lam[k],lam[j]),mul(N[i][k],N[k][j]))));
}
let contraction=R(0);for(let i=0;i<2;i++)for(let j=0;j<2;j++)contraction=add(contraction,mul(v[i],mul(D2[i][j],v[j])));
assert(eq(D2[0][0],R(1,8))&&eq(D2[1][1],R(1,8))&&eq(D2[0][1],R(1,2))&&eq(D2[1][0],R(1,2)),'Frechet result');
assert(eq(contraction,R(-3,4)),'negative weighted curvature');
// Independent closed-form expansion M+tN: lambda_-=t-sqrt(1+t^2/4),
// P_-=(I-(M+t offdiag(.5)) /sqrt(1+t^2/4))/2.
// Exact Taylor coefficients through t^2 from sqrt=1+t^2/8, inverse=1-t^2/8.
const minusLambda=[R(1),R(-1),R(1,8)]; // -lambda_-
// P_- expansion matrix: P11=1-t^2/16, P22=t^2/16, P12=-t/4
const Pseries=[[[R(1),R(0),R(-1,16)],[R(0),R(-1,4),R(0)]],[[R(0),R(-1,4),R(0)],[R(0),R(0),R(1,16)]]];
let check=0;
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let t2=R(0);for(let k=0;k<=2;k++)t2=add(t2,mul(minusLambda[k],Pseries[i][j][2-k]));
 assert(eq(mul(R(2),t2),D2[i][j]),'closed form expansion '+i+j);check++;
}
console.log(JSON.stringify({D2:D2.map(r=>r.map(fmt)),weighted:fmt(contraction),independent_closed_form_entries:check},null,2));
