"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
  function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const d=gcd(a,b);return[a/d,b/d]}
  const mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]), add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), div=(a,b)=>q(a[0]*b[1],a[1]*b[0]), neg=a=>q(-a[0],a[1]), abs=a=>q(a[0]<0n?-a[0]:a[0],a[1]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], le=(a,b)=>a[0]*b[1]<=b[0]*a[1], sq=a=>mul(a,a);
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function moment(j,m,step=1){let s=q(0);for(let i=0;i<=m;i++)s=add(s,q((i%2?-1n:1n)*binom(m,i),j+step*i+1));return s}
  const zm=(j,m)=>mul(q(2),moment(j,m,2));
  let sign=0, flux=0, inequalities=0;
  for(let m=4;m<=15;m++)for(let n=4;n<=15;n++){
    const radial=mul(q(1,2),moment(1,4*m));
    const i=mul(q(4*n*n),zm(2,4*n-2));
    const z=add(mul(q(-2*n),zm(0,4*n-1)),mul(q(4*n*(2*n-1)),zm(2,4*n-2)));
    const direct=mul(q(-2),mul(radial,z));
    const parts=mul(q(4),mul(radial,i));
    assert(eq(direct,parts)&&direct[0]>0n,"signed swirl transfer integral");
    assert(neg(direct)[0]<0n,"sign reversal");
    sign+=2;
    const total=add(mul(q(-2*n),zm(0,2*n-1)),mul(q(4*n*(2*n-1)),zm(2,2*n-2)));
    assert(eq(total,q(0)),"zero cylindrical side flux");
    assert(eq(radial,q(1,2*(4*m+1)*(4*m+2))),"radial moment");
    flux++;
  }
  let seed=0x5ca1ab1e;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
  for(let k=0;k<4096;k++){
    const r=q(1+rand(100),1+rand(100)),ur=q(rand(201)-100,1+rand(100)),ut=q(rand(201)-100,1+rand(100));
    const G=abs(mul(r,ut)), a=div(ur,r), b=div(ut,r);
    const j=div(mul(ur,sq(ut)),r);
    const prod=mul(G,abs(mul(a,b)));
    const bound=mul(div(G,q(2)),add(sq(a),sq(b)));
    assert(eq(abs(j),prod)&&le(prod,bound),"angular dissipation bound");
    assert(j[0]===0n||((j[0]>0n)===(ur[0]>0n)),"inflow/outflow work sign");
    inequalities++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",signed_transfer_fixtures:sign,cylindrical_flux_fixtures:flux,pointwise_inequality_fixtures:inequalities,total:sign+flux+inequalities,scope:"exact rational profile integrals and algebra; no PDE evolution or continuum theorem verification",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
