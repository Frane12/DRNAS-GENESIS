// Exact rational regression for the abstract moment/Hilbert obstruction.
"use strict";
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const k=gcd(n,d);return [n/k,d/k]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>Q(-a[0],a[1]);const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
let checks=0;function ck(x){if(!x)throw Error("rational regression failed check "+checks);checks++}
const zero=Q(0),one=Q(1),two=Q(2),H=Q(1,4096),kap=Q(1,32768),v=Q(1,4),p0=Q(17,65536),g0=Q(23,65536);
ck(lt(pow(g0,4),mul(Q(9,1000),mul(pow(H,3),add(one,v))))); // C_T^4=9/(100 pi²)>9/1000
ck(lt(pow(p0,4),mul(Q(64,243),pow(H,3))));
ck(lt(Q(6,4096n**2n),Q(1,262144)));ck(lt(Q(9,4096n**2n),Q(1,262144)));
for(let k=1;k<=256;k++){
 let Z=Q(k), U=mul(Q(65536),add(one,div(one,Z))), A=mul(H,pow(Z,3)), B=mul(add(one,v),div(pow(A,2),Z));
 let P=mul(p0,pow(Z,3)), GA=mul(A,mul(g0,pow(Z,2))), c=div(Z,U), m=div(A,Z), gam=div(c,m), del=sub(one,gam), x=div(mul(v,gam),mul(two,del));
 let w=[div(v,mul(sub(one,x),sub(two,x))),sub(one,div(v,sub(one,x))),div(v,sub(two,x))];
 let q=[neg(mul(Q(7,4096),x)),div(add(Q(11),mul(Q(17),x)),mul(Q(65536),sub(Q(3,4),x))),div(sub(Q(6),mul(Q(17),x)),Q(8192))];
 let xs=[x,one,two],sum=f=>xs.reduce((s,xx,i)=>add(s,f(xx,w[i],q[i])),zero);
 ck(lt(zero,x)&&lt(x,Q(1,248))||eq(x,Q(1,248)));
 ck(w.every(t=>lt(zero,t)));ck(eq(sum((xx,ww)=>ww),one));
 ck(eq(sum((xx,ww)=>mul(ww,xx)),one));
 ck(eq(sum((xx,ww)=>mul(ww,pow(xx,2))),add(one,v)));
 ck(eq(sum((xx,ww)=>div(ww,xx)),div(one,gam)));
 ck(eq(sum((xx,ww,qq)=>div(mul(ww,qq),xx)),zero));
 ck(eq(sum((xx,ww,qq)=>mul(ww,qq)),p0));
 ck(eq(sum((xx,ww,qq)=>mul(mul(ww,qq),xx)),g0));
 ck(lt(sum((xx,ww,qq)=>div(mul(ww,pow(qq,2)),xx)),Q(1,262144)));
 ck(lt(sum((xx,ww,qq)=>mul(ww,pow(qq,2))),Q(1,262144)));
 ck(eq(mul(Q(-2),Z),neg(mul(Q(65536),mul(kap,Z)))));
 ck(eq(mul(kap,pow(Z,3)),mul(two,sub(P,A))));
 ck(eq(mul(Q(3),mul(H,mul(kap,pow(Z,5)))),mul(two,sub(GA,B))));
 let xi=div(GA,A),j=add(sub(div(B,A),mul(two,c)),mul(c,gam)),n=sub(xi,mul(c,sub(Q(3),gam)));
 ck(!lt(n,mul(Q(20,65536),pow(Z,2))));
 ck(!lt(sub(n,j),mul(kap,pow(Z,2))));
 ck(lt(zero,sub(GA,mul(add(m,div(mul(v,m),del)),P))));
 let b_model=mul(Q(5),mul(add(one,v),kap)),b_fixed=sub(mul(Q(7),kap),mul(Q(4),mul(x,H)));
 ck(!lt(neg(mul(Q(77,124),kap)),sub(b_model,b_fixed)));
}
console.log("ABSTRACT_MOMENT_HILBERT_TENSOR_EXACT",checks,"PASS (finite regressions; proof is analytic; not NS)");
