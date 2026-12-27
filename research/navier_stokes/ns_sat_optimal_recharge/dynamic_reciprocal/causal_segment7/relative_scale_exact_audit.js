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
const third=R(1,3),twoThird=R(2,3),le=(a,b)=>{if(a[0]*b[1]>b[0]*a[1])throw Error('inequality failed');checks++},cube=a=>mul(sq(a),a);
let nonzero=0;
for(let i=1;i<=128;i++)for(let active=0;active<=1;active++){
 const Z=J(i+2,(i%11)-5,(i%17)-8),A=J(3*i+4,(i%13)-6,(i%19)-9);
 if(active)Z[1]=R(i%11+1);
 const M=active?Z:J(i+7),a=jdiv(A,jm(M,M));
 const D=ja(ji(A),ji(jm(Z,jm(M,M))));
 const p=l1(A),q=add(l1(Z),mul(two,l1(M))),pp=l2(A),qp=add(l2(Z),mul(two,l2(M)));
 const w=div(Z[0],add(Z[0],a[0])),v=sub(one,w);
 const sig=neg(mul(half,l1(D))),sigp=neg(mul(half,l2(D)));
 const dd=add(mul(half,l2(D)),sq(sig));
 eq(sig,mul(half,add(mul(w,p),mul(v,q))));
 eq(sigp,mul(half,sub(add(mul(w,pp),mul(v,qp)),mul(mul(w,v),sq(sub(p,q))))));
 eq(sigp,sub(sq(sig),dd));
 eq(sub(sigp,mul(twoThird,sq(sig))),sub(mul(third,sq(sig)),dd));
 if(sig[0]!==0n){const chi=div(dd,sq(sig));nonzero++;eq(sigp,mul(sub(one,chi),sq(sig)));eq(sub(sigp,mul(twoThird,sq(sig))),mul(sub(third,chi),sq(sig)));eq(neg(div(sigp,sq(sig))),sub(chi,one));}
 const z0=Z[0],A0=A[0],M0=M[0],D0=D[0],a0=a[0];
 le(one,mul(D0,A0));le(one,mul(D0,mul(z0,sq(M0))));
 // cubes of the two dimensionless d^(4/3) bounds
 le(div(one,mul(A0,D0)),one);le(div(cube(z0),mul(D0,sq(cube(M0)))),one);
 // cube of d^(-4/3) Z/M² <= Z
 le(div(cube(z0),mul(sq(D0),sq(cube(M0)))),cube(z0));
 // min(A2^(1/3),Z² A2^(-1/3)) <= Z; cube both and use exact min.
 const b1=A0,b2=div(sq(cube(z0)),A0);le(b1[0]*b2[1]<=b2[0]*b1[1]?b1:b2,cube(z0));
 // record-clock cube d^(-2/3) <= Z on active record
 if(active)le(div(one,D0),cube(z0));
 // everywhere ratio-weighted reciprocal-scale clock
 le(div(sq(div(z0,M0)),D0),cube(z0));
}
for(const [p,q,want] of [[3,5,R(-1,9)],[4,5,R(1,6)]]){
 const alpha=R(p,q),beta=mul(R(3,2),alpha);eq(sub(one,div(one,beta)),want);
}
const result={exact_checks:checks,jet_cases:256,nonzero_sigma:nonzero,scope:'algebraic identities and positive-number inequalities only'};

console.log(JSON.stringify(result));
