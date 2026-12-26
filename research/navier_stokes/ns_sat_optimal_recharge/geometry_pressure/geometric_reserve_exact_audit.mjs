// Exact arithmetic unit audit of the quartic low-advector cancellation.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]);

const V=x=>x.map(n=>q(n)),va=(a,b)=>a.map((x,j)=>add(x,b[j])),vs=(a,b)=>a.map((x,j)=>sub(x,b[j])),sc=(a,f)=>a.map(x=>mul(x,f)),dot=(a,b)=>a.reduce((s,x,j)=>add(s,mul(x,b[j])),q(0)),norm=a=>dot(a,a);
const MA=(a,b)=>a.map((x,i)=>va(x,b[i])),MS=(a,b)=>a.map((x,i)=>vs(x,b[i])),MC=(a,f)=>a.map(x=>sc(x,f)),MV=(a,b)=>a.map(x=>dot(x,b)),MT=a=>a[0].map((x,i)=>a.map(r=>r[i])),MM=(a,b)=>a.map(x=>MT(b).map(y=>dot(x,y))),F=(a,b)=>a.reduce((s,x,i)=>add(s,dot(x,b[i])),q(0)),tr=a=>a.reduce((s,x,i)=>add(s,x[i]),q(0)),I=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>q(i===j?1:0))),outer=(a,b)=>a.map(x=>sc(b,x)),tf=a=>MS(a,MC(I(a.length),div(tr(a),q(a.length))));
const eq=(a,b)=>sub(a,b)[0]===0n;const e=V([1,0,0]);const data=[];
for(let n=1;n<=64;n++){
 const alpha=q((n%7)-3,2),s=V([0, (n%5)-2,(n%3)+1]),T=[[q(n%4-2),q(n%3-1)],[q(n%3-1),q(2-n%4)]],g=q(n+1),C=V([0,n%4-1,2-n%5]),Gnu=q(n%9-4);
 const S=[[alpha,s[1],s[2]],[s[1],sub(T[0][0],mul(q(1,2),alpha)),T[0][1]],[s[2],T[1][0],sub(T[1][1],mul(q(1,2),alpha))]];
 const P0=[[q(n%6-2),q(1),q(-2)],[q(1),q(n%5-1),q(3)],[q(-2),q(3),q(-(n%6-2)-(n%5-1))]];
 const VS=[[q(n%3-1,7),q(1,9),q(-1,11)],[q(1,9),q(2,7),q(3,13)],[q(-1,11),q(3,13),q(-(n%3-1)-2,7)]];
 const P=MA(P0,MC(I(3),mul(q(1,3),sub(mul(q(1,2),g),F(S,S)))));
 const O2=[[q(0),q(0),q(0)],[q(0),mul(q(-1,4),g),q(0)],[q(0),q(0),mul(q(-1,4),g)]];
 const DS=MA(MC(MA(MA(MM(S,S),O2),P),q(-1)),VS);const xi=va(s,C);const da=add(dot(e,MV(DS,e)),mul(q(2),dot(xi,MV(S,e))));const ds=vs(vs(va(MV(DS,e),MV(S,xi)),sc(e,da)),sc(xi,alpha));
 const VAlpha=add(VS[0][0],mul(q(2),dot(s,C)));const T2=F(T,T);const expected_da=add(add(add(add(add(mul(q(-1,2),mul(alpha,alpha)),mul(q(5,3),norm(s))),mul(q(1,3),T2)),mul(q(-1,6),g)),neg(P0[0][0])),VAlpha);
 const expected_s=add(add(mul(q(-2),mul(alpha,norm(s))),neg(dot(s,MV(P0,e)))),dot(s,va(MV(VS,e),vs(MV(S,C),sc(C,alpha)))));
 if(!eq(da,expected_da)||!eq(dot(s,ds),expected_s))throw Error("alpha or s");
 const dg=add(mul(q(2),mul(alpha,g)),Gnu);const dr=add(add(mul(alpha,da),mul(q(5,6),dot(s,ds))),mul(q(1,12),dg));
 const vres=add(add(mul(alpha,VAlpha),mul(q(5,6),dot(s,va(MV(VS,e),vs(MV(S,C),sc(C,alpha)))))),mul(q(1,12),Gnu));
 const expected_r=add(add(add(add(mul(q(-1,2),mul(mul(alpha,alpha),alpha)),mul(q(1,3),mul(alpha,T2))),neg(mul(alpha,P0[0][0]))),mul(q(-5,6),dot(s,MV(P0,e)))),vres);
 if(!eq(dr,expected_r))throw Error("stock cancellation");
 const K=[[q(0),neg(xi[1]),neg(xi[2])],[xi[1],q(0),q(0)],[xi[2],q(0),q(0)]];const frame=MA(DS,MS(MM(S,K),MM(K,S)));const tang=x=>x.slice(1).map(r=>r.slice(1));const dt=tf(tang(frame));const st=s.slice(1),ct=C.slice(1);
 const expected_T=MA(MS(MS(MC(T,alpha),MC(tf(outer(st,st)),q(3))),tf(tang(P0))),MS(tf(tang(VS)),tf(MA(outer(st,ct),outer(ct,st)))));
 if(!dt.every((r,i)=>r.every((x,j)=>eq(x,expected_T[i][j]))))throw Error("plane strain");
 // orientation derivative of pressure using arbitrary trace-free material derivative; norm derivative is unaffected by this cancellation.
 const DP=[[q(2),q(-1),q(3)],[q(-1),q(-1),q(2)],[q(3),q(2),q(-1)]];
 const dp=add(DP[0][0],mul(q(2),dot(xi,MV(P0,e))));const after=add(dr,mul(q(5,12),dp));
 const afterexp=add(add(add(add(mul(q(-1,2),mul(mul(alpha,alpha),alpha)),mul(q(1,3),mul(alpha,T2))),neg(mul(alpha,P0[0][0]))),vres),add(mul(q(5,12),DP[0][0]),mul(q(5,6),dot(C,MV(P0,e)))));
 if(!eq(after,afterexp))throw Error("pressure orientation");
 data.push({case:n,alpha:"0",rotation:"0",plane_strain:"0",reserve:"0",pressure_orientation:"0"});
}
console.log(JSON.stringify(data,null,2));
