// Exact rational jets. Run with node; no trajectory or sign claim.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero den');if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a);
const one=R(1),two=R(2),half=R(1,2),four=R(4);
const J=(a,b=0,c=0)=>[R(a),R(b),R(c)],ja=(a,b)=>a.map((x,i)=>add(x,b[i]));
const jm=(a,b)=>[mul(a[0],b[0]),add(mul(a[1],b[0]),mul(a[0],b[1])),add(add(mul(a[2],b[0]),mul(two,mul(a[1],b[1]))),mul(a[0],b[2]))];
const ji=a=>{const x=div(one,a[0]),y=neg(mul(a[1],sq(x))),v=sub(mul(two,mul(sq(a[1]),mul(sq(x),x))),mul(a[2],sq(x)));return [x,y,v];};
const jdiv=(a,b)=>jm(a,ji(b)),l1=a=>div(a[1],a[0]),l2=a=>sub(div(a[2],a[0]),sq(l1(a)));
let checks=0; const eq=(a,b)=>{if(a[0]!==b[0]||a[1]!==b[1])throw Error('mismatch '+a+' '+b);checks++;};
for(let i=1;i<=128;i++)for(let active=0;active<=1;active++){
 const Z=J(i+2,(i%11)-5,(i%17)-8),A=J(3*i+4,(i%13)-6,(i%19)-9);
 if(active)Z[1]=R(i%11+1);
 const M=active?Z:J(i+7),a=jdiv(A,jm(M,M));
 const D=ja(ji(A),ji(jm(Z,jm(M,M)))),other=jdiv(ja(Z,a),jm(Z,A));
 D.forEach((v,j)=>eq(v,other[j]));
 const logd=mul(half,l1(D)),dd=add(mul(half,l2(D)),sq(logd));
 const rhs=neg(mul(half,add(mul(div(a[0],add(Z[0],a[0])),add(l1(Z),mul(two,l1(M)))),mul(div(Z[0],add(Z[0],a[0])),l1(A)))));
 eq(logd,rhs);eq(logd,mul(half,sub(sub(l1(ja(Z,a)),l1(Z)),l1(A))));
 eq(dd,add(mul(half,sub(sub(l2(ja(Z,a)),l2(Z)),l2(A))),sq(logd)));
 eq(dd,sub(mul(half,div(D[2],D[0])),div(sq(l1(D)),four)));
 const c=div(mul(Z[0],a[0]),add(Z[0],a[0]));eq(div(one,D[0]),mul(sq(M[0]),c));
 const de=R(i+3,17),s=R(i+1,19),L0=R(3,7),K0=R(11,5),cp=R(5,13);
 const L=mul(mul(L0,s),de),K=div(K0,mul(s,de)),pair=mul(cp,de);
 eq(mul(L,K),mul(L0,K0));eq(mul(pair,K),div(mul(cp,K0),s));
}
const result={exact_checks:checks,jet_cases:256,scope:'algebraic identities only'};
console.log(JSON.stringify(result));
