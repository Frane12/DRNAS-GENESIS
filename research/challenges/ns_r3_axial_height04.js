"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
  function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const d=gcd(a,b);return[a/d,b/d]}
  const mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]), add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,q(-b[0],b[1])), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], le=(a,b)=>a[0]*b[1]<=b[0]*a[1], pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n));
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function M(j,m,x){let s=q(0);for(let i=0;i<=m;i++)s=add(s,mul(q((i%2?-1n:1n)*binom(m,i),j+i+1),pow(x,j+i+1)));return s}
  function E(m,x){return add(sub(M(0,2*m,x),mul(q(2*m),M(1,2*m-1,x))),mul(q(2*m*m),M(2,2*m-2,x)))}
  function minus(m,x){return mul(q(2*m*m),M(2,2*m-2,x))}
  function plus(m,x){return add(sub(mul(q(2),M(0,2*m,x)),mul(q(4*m),M(1,2*m-1,x))),mul(q(2*m*m),M(2,2*m-2,x)))}
  let trace=0,sharp=0,angular=0,budget=0;
  for(let m=4;m<=15;m++)for(let k=2;k<=33;k++){
    const x=q(1,k*k),f2=mul(x,pow(sub(q(1),x),2*m));
    const e1=E(m,x),e2=sub(E(m,q(1)),e1);
    assert(eq(sub(e1,minus(m,x)),f2),"inner completed square");
    assert(eq(sub(e2,sub(plus(m,q(1)),plus(m,x))),f2),"outer completed square");
    assert(le(mul(q(2),f2),add(e1,e2)),"two-sided radial trace");
    trace++;
  }
  for(let B=2;B<=65;B++){
    const inner=q(1),mid=sub(q(1),q(1,B*B)),outer=q(5,4*B*B);
    assert(eq(add(add(inner,mid),outer),add(q(2),q(1,4*B*B))),"sharpness control");
    sharp++;
  }
  let seed=0x2036de7c;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
  const coeff=()=>BigInt(rand(41)-20);
  for(let k=0;k<2048;k++){
    // twice the circle mean of the sum of squares of the two relevant
    // Cartesian directional-derivative components; Parseval, integer coefficients.
    const f0=coeff(),fr0=coeff();
    let twiceMean=2n*(f0*f0+fr0*fr0),extra=0n;
    for(let n=1;n<=8;n++){
      const Rc=coeff(),Rs=coeff(),Tc=coeff(),Ts=coeff(),Dc=coeff(),Ds=coeff();
      const P=BigInt(n)*Rs-Tc,Q=-BigInt(n)*Rc-Ts;
      extra+=P*P+Q*Q+Dc*Dc+Ds*Ds;
    }
    twiceMean+=extra;
    assert(twiceMean>=2n*(f0*f0+fr0*fr0),"azimuthal projection Jensen");
    angular++;
    // Arbitrary heights, radii, and time cells, with threshold gamma*=1/3 and nu=1.
    const a=1+rand(20); let lhs=q(0),rhs=q(0);
    for(let j=0;j<12;j++){
      const R=1+rand(a),G=q(rand(31)-15,9),h=1+rand(12),dt=q(1,1+rand(10));
      const mass=mul(q(h),dt);
      rhs=add(rhs,mul(mass,mul(pow(G,2),q(1,R*R))));
      if(3n*(G[0]<0n?-G[0]:G[0])>=G[1])lhs=add(lhs,mul(mass,q(1,9*a*a)));
    }
    assert(le(lhs,rhs),"critical active-height budget");
    budget++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",radial_trace_fixtures:trace,sharp_constant_fixtures:sharp,angular_projection_fixtures:angular,critical_height_budget_fixtures:budget,total:trace+sharp+angular+budget,scope:"rational profile identities, finite Fourier algebra and finite weighted sums; not a PDE solver or formal theorem checker",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
