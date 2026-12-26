function auditGram(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]};
const plus=(...v)=>v.reduce((x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),q(0)),neg=x=>q(-x[0],x[1]),sub=(a,b)=>plus(a,neg(b)),mul=(...v)=>v.reduce((x,y)=>q(x[0]*y[0],x[1]*y[1]),q(1)),div=(a,b)=>mul(a,q(b[1],b[0])),sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const check=(v,s)=>{if(!v)throw Error(s)};let seed=262618n;const rand=()=>{seed=seed*48271n%2147483647n;return 1n+seed%100n};
let pluspos=0,minuspos=0,zeros=0;
for(let j=0;j<4096;j++){
 const lam=[q(rand()),q(rand()+101n),q(rand()+202n),q(rand()+303n)],w=lam.map(()=>q(rand(),rand())),J=lam.slice(0,3).map(()=>q(rand()-50n,rand()));J.push(neg(plus(...J)));
 const moment=(r,weights)=>plus(...lam.map((l,i)=>mul(weights[i],...Array.from({length:r},()=>l))));
 const U=moment(0,w),Z=moment(1,w),A=moment(2,w),B=moment(3,w),P=moment(1,J),GA=moment(2,J),nu=q(rand(),rand());
 let G=sub(mul(U,A),sq(Z)),F=sub(mul(U,B),mul(Z,A)),H=sub(mul(Z,B),sq(A));
 let pairG=q(0),pairF=q(0),pairH=q(0),triple=q(0);
 for(let i=0;i<lam.length;i++)for(let k=i+1;k<lam.length;k++){
  const W=mul(w[i],w[k],sq(sub(lam[k],lam[i])));
  pairG=plus(pairG,W);pairF=plus(pairF,mul(W,plus(lam[i],lam[k])));pairH=plus(pairH,mul(W,lam[i],lam[k]));
  for(let l=0;l<lam.length;l++)triple=plus(triple,mul(W,J[l],sub(lam[l],lam[i]),sub(lam[l],lam[k])));
 }
 check(eq(G,pairG)&&eq(F,pairF)&&eq(H,pairH),"pair weights");
 let norm=sub(mul(G,GA),mul(F,P));check(eq(norm,triple),"triple determinant");
 let Up=neg(mul(q(2),nu,Z)),Zp=mul(q(2),sub(P,mul(nu,A))),Ap=mul(q(2),sub(GA,mul(nu,B)));
 let num=plus(mul(G,Ap),neg(mul(F,Zp)),mul(H,Up));
 check(eq(num,mul(q(2),norm)),"viscous row cancellation");
 check(eq(plus(mul(G,B),neg(mul(F,A)),mul(H,Z)),q(0)),"zero determinant viscosity");
 let m=div(A,Z),c=div(Z,U),D=sub(m,c),V=sub(div(B,A),m),CN=sub(div(GA,A),div(P,Z));
 check(eq(div(norm,G),sub(GA,mul(div(F,G),P))),"source");
 check(eq(div(norm,mul(G,A)),sub(CN,mul(div(V,D),div(P,Z)))),"common covariance");
 if(num[0]>0n)pluspos++;else if(num[0]<0n)minuspos++;else zeros++;
}
return {exact_cases:4096,positive_numerator:pluspos,negative_numerator:minuspos,zero_numerator:zeros,scope:"rational moment algebra with arbitrary zero-sum signed modal transfers; not actual NS realizability"};
}
console.log(JSON.stringify(auditGram(),null,2));
