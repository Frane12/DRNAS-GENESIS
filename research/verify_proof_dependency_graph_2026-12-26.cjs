const fs=require("node:fs");
function exactAudit(graph){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]};
const plus=(...v)=>v.reduce((x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),q(0)),neg=x=>q(-x[0],x[1]),sub=(a,b)=>plus(a,neg(b)),mul=(...v)=>v.reduce((x,y)=>q(x[0]*y[0],x[1]*y[1]),q(1)),div=(a,b)=>mul(a,q(b[1],b[0])),sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],ge=(a,b)=>a[0]*b[1]>=b[0]*a[1];
const check=(v,s)=>{if(!v)throw Error(s)};let seed=262621n;const rand=()=>{seed=seed*48271n%2147483647n;return 1n+seed%100n};
let nodes=new Set();for(const n of graph){check(!nodes.has(n.id)&&n.deps.every(x=>nodes.has(x)),"graph cycle/order");check(n.domain!=="R3"||n.deps.every(d=>graph.find(x=>x.id===d).domain==="R3"),"domain crossing");nodes.add(n.id)}
check(eq(mul(q(27,16),q(64,243)),q(4,9)),"record clock");
check(eq(mul(q(27,128),q(64,243)),q(1,18)),"Z max derivative");
check(eq(mul(q(27,4),q(64,27)),q(16)),"Young coefficient");
check(eq(mul(q(9,4),q(4,3)),q(3)),"D3 Sobolev");
check(ge(q(169),plus(q(78),mul(q(52),q(3,2)))),"periodic lattice constant");
for(let j=0;j<4096;j++){
const lam=[q(rand()),q(rand()+101n),q(rand()+202n)],w=[q(rand(),rand()),q(rand(),rand()),q(rand(),rand())];
const mom=r=>plus(...lam.map((l,i)=>mul(w[i],...Array.from({length:r},()=>l))));
let E=div(mom(0),q(2)),Z=mom(1),A=mom(2),B=mom(3),M=mul(Z,q(rand()+1n)),E0=mul(E,q(rand()+1n)),Z0=div(M,q(rand()+1n)),X=div(M,Z0),z=div(Z,M),m=div(A,Z),c=div(Z,mul(q(2),E)),d=sub(m,c),V=sub(div(B,A),m),K=div(mul(q(2),E,A),sq(M)),QJ=div(mul(q(2),sq(E0),A),mul(M,E,Z0));
let gram=sub(mul(q(2),E,A),sq(Z)),pair=q(0);for(let i=0;i<3;i++)for(let k=i+1;k<3;k++)pair=plus(pair,mul(w[i],w[k],sq(sub(lam[i],lam[k]))));
check(eq(gram,pair)&&gram[0]>0n,"pair Gram");
check(eq(K,div(mul(sq(div(E,E0)),QJ),X))&&ge(K,sq(z))&&ge(QJ,K),"record gate");
let ell=mul(m,plus(q(1),div(V,d))),pi=div(mul(c,m,V),d);
check(eq(plus(A,neg(mul(ell,Z)),mul(q(2),E,pi)),q(0))&&eq(plus(B,neg(mul(ell,A)),mul(pi,Z)),q(0)),"Gram polynomial");
let JE=plus(mul(A,V),mul(Z,sq(d)));
check(eq(sub(plus(V,d),div(JE,A)),div(mul(c,d),m))&&ge(plus(V,m,c),div(JE,A)),"actual JE+slack");
let nu=q(rand(),rand()),P=q(rand()-50n),GA=q(rand()-50n),Mp=q(rand(),rand()),Ep=neg(mul(nu,Z)),Ap=mul(q(2),sub(GA,mul(nu,B)));
let kp=plus(div(Ap,A),div(Ep,E),neg(div(mul(q(2),Mp),M))),rhs=plus(div(mul(q(2),GA),A),neg(mul(q(2),nu,plus(div(B,A),c))),neg(div(mul(q(2),Mp),M)));
check(eq(kp,rhs),"K log");
check(eq(plus(div(B,A),c),plus(V,m,c)),"K cost");
}
return {graph_nodes:graph.length,acyclic:true,domain_separation:true,exact_finite_rational_tests:4096,constants_checked:5,scope:"algebra and graph only, not a continuum theorem"};
}
const graph=JSON.parse(fs.readFileSync(process.argv[2]||"DRNAS_PROOF_DEPENDENCY_GRAPH_2026-12-26.json","utf8"));
console.log(JSON.stringify(exactAudit(graph),null,2));
