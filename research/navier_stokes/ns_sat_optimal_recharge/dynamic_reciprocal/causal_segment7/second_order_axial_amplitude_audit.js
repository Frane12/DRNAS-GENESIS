// Exact rational axial second-order amplitude and ratio identities.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero den');if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cb=a=>mul(sq(a),a);
const one=R(1),two=R(2),three=R(3),c=R(13,4),zero=R(0);
const J=(a,b=0,c=0)=>[R(a),R(b),R(c)],ja=(a,b)=>a.map((x,i)=>add(x,b[i])),jn=a=>a.map(neg),js=(a,b)=>ja(a,jn(b)),scale=(x,a)=>x.map(v=>mul(v,a));
const jm=(a,b)=>[mul(a[0],b[0]),add(mul(a[1],b[0]),mul(a[0],b[1])),add(add(mul(a[2],b[0]),mul(two,mul(a[1],b[1]))),mul(a[0],b[2]))];
const ji=a=>{const x=div(one,a[0]),y=neg(mul(a[1],sq(x))),v=sub(mul(two,mul(sq(a[1]),cb(x))),mul(a[2],sq(x)));return [x,y,v];};
const jd=(a,b)=>jm(a,ji(b));
const hj=s=>jd(jm(jm(s,s),s),ja(J(1),s[0][0]<0n?jn(s):s));
let checks=0;const eq=(a,b)=>{if(a[0]!==b[0]||a[1]!==b[1])throw Error('mismatch '+a+' '+b);checks++;};
for(let i=1;i<=128;i++)for(let branch=0;branch<2;branch++){
 let U=J((i%7)+1,(i%11)-5,(i%13)-6),V=J((i%7)+3,(i%17)-8,(i%19)-9);
 if(branch)V[0]=neg(V[0]);
 const q=js(U,V),H=js(hj(U),hj(V)),W=scale(jd(H,q),c),B=scale(jm(H,q),c);
 jm(W,jm(q,q)).forEach((v,j)=>eq(v,B[j]));
 const Wd=mul(c,sub(div(H[1],q[0]),div(mul(H[0],q[1]),sq(q[0]))));
 const Wdd=mul(c,add(sub(sub(div(H[2],q[0]),div(mul(H[0],q[2]),sq(q[0]))),div(mul(two,mul(H[1],q[1])),sq(q[0]))),div(mul(two,mul(H[0],sq(q[1]))),cb(q[0]))));
 eq(Wd,W[1]);eq(Wdd,W[2]);
 const rho=[R(i+3),q[0],q[1]], b=jn(jd(q,rho));
 const S=jd(jm(W,jm(b,b)),rho);
 eq(S[0],div(B[0],cb(rho[0])));eq(S[1],div(add(B[1],mul(three,mul(b[0],B[0]))),cb(rho[0])));
 const rb=div(neg(q[1]),mul(q[0],b[0])),rc=neg(div(B[1],mul(three,mul(b[0],B[0]))));
 eq(rc,sub(mul(R(2,3),rb),div(W[1],mul(three,mul(b[0],W[0])))));
 const C=jm(W,jm(b,b));
 eq(S[2],div(add(add(C[2],mul(two,mul(b[0],C[1]))),mul(add(b[1],sq(b[0])),C[0])),rho[0]));
}
const result=checks;
console.log(result+' exact regressions');
