// Exact capped axial secant W_i, W_ij and signed common/relative derivative regression.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero den');if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cb=a=>mul(sq(a),a),abs=a=>a[0]<0n?neg(a):a;
const one=R(1),two=R(2),three=R(3),four=R(4),c=R(13,4),zero=R(0);
const h=x=>div(cb(x),add(abs(x),one)),hp=x=>add(sub(mul(two,abs(x)),one),div(one,sq(add(abs(x),one)))),hpp=x=>mul(R(x[0]<0n?-1:x[0]>0n?1:0),sub(two,div(two,cb(add(abs(x),one)))));
let checks=0;const eq=(a,b)=>{if(a[0]!==b[0]||a[1]!==b[1])throw Error('mismatch '+a+' '+b);checks++;};const pos=a=>{if(a[0]<0n)throw Error('negative');checks++;};
for(let i=1;i<=128;i++)for(let branch=0;branch<2;branch++){
 let U=R(i%7+1),V=R(i%7+3);if(branch)V=neg(V);
 let q=sub(U,V),m=div(add(U,V),two),H=sub(h(U),h(V)),hpU=hp(U),hpV=hp(V),h2U=hpp(U),h2V=hpp(V);
 let W=mul(c,div(H,q)),Wm=mul(c,div(sub(hpU,hpV),q)),Wq=mul(c,sub(div(add(hpU,hpV),mul(two,q)),div(H,sq(q)))),
 Wmm=mul(c,div(sub(h2U,h2V),q)),Wmq=mul(c,sub(div(add(h2U,h2V),mul(two,q)),div(sub(hpU,hpV),sq(q)))),
 Wqq=mul(c,add(sub(div(sub(h2U,h2V),mul(four,q)),div(add(hpU,hpV),sq(q))),div(mul(two,H),cb(q))));
 pos(W);pos(mul(m,Wm));pos(mul(q,Wq));pos(Wmm);pos(Wqq);pos(sub(mul(Wmm,Wqq),sq(Wmq)));
 let a=R(i%11-5),av=R(i%17-8),j=R(i%13-6),jv=R(i%19-9),md=div(add(a,av),two),qd=sub(a,av),mdd=div(add(j,jv),two),qdd=sub(j,jv);
 let Hd=sub(mul(hpU,a),mul(hpV,av)),Hdd=sub(add(mul(h2U,sq(a)),mul(hpU,j)),add(mul(h2V,sq(av)),mul(hpV,jv)));
 let Wd=mul(c,sub(div(Hd,q),div(mul(H,qd),sq(q))));
 let Wdd=mul(c,add(sub(sub(div(Hdd,q),div(mul(H,qdd),sq(q))),div(mul(two,mul(Hd,qd)),sq(q))),div(mul(two,mul(H,sq(qd))),cb(q))));
 eq(Wd,add(mul(Wm,md),mul(Wq,qd)));
 eq(Wdd,add(add(mul(Wm,mdd),mul(Wq,qdd)),add(add(mul(Wmm,sq(md)),mul(two,mul(Wmq,mul(md,qd)))),mul(Wqq,sq(qd)))));
 // raw pressure production coefficients sum equals derivative of B=Wq²
 eq(add(mul(sq(q),mul(Wm,md)),mul(qd,mul(q,add(mul(two,W),mul(q,Wq))))),mul(c,add(mul(Hd,q),mul(H,qd))));
}
const result=checks;
console.log(result+' exact regressions');
