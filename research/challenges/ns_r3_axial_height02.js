"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
  function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const d=gcd(a,b);return [a/d,b/d]}
  const mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]), add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), div=(a,b)=>q(a[0]*b[1],a[1]*b[0]), neg=a=>q(-a[0],a[1]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  function pow(a,n){if(n<0)return pow(q(a[1],a[0]),-n);return q(a[0]**BigInt(n),a[1]**BigInt(n))}
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function mom(j,m,step=1){let s=q(0);for(let i=0;i<=m;i++)s=add(s,q((i%2?-1n:1n)*binom(m,i),j+step*i+1));return s}
  let profiles=0, clock=0, pressure=0;
  for(let m=4;m<=15;m++)for(let n=4;n<=15;n++){
    const radial=mom(1,2*m), axial=mul(q(2),mom(0,2*n,2));
    const axDer=mul(q(8*n*n),mom(2,2*n-2,2));
    const e=mul(q(1,2),mul(radial,axial));
    const gp=mul(q(4*m*m),mul(mom(2,2*m-2),axial));
    const direct=mul(axial,add(add(mul(q(2),mom(0,2*m)),mul(q(-4*m),mom(1,2*m-1))),mul(q(4*m*m),mom(2,2*m-2))));
    const gz=mul(radial,axDer);
    assert(eq(gp,direct),"radial gradient vs integration by parts");
    assert(e[0]>0n&&gp[0]>0n&&gz[0]>0n,"positive energy and dissipation");
    profiles++;
    for(let k=2;k<=17;k++){
      const h=q(1,k),a=pow(h,2);
      const G=add(mul(gp,pow(h,-3)),mul(gz,pow(h,-1)));
      const aDot=neg(mul(div(q(2),e),add(div(gp,a),gz)));
      const hDot=div(aDot,mul(q(2),h));
      assert(eq(mul(e,hDot),neg(G)),"energy derivative mismatch");
      assert(eq(div(mul(a,aDot),q(-2)),div(add(gp,mul(gz,a)),e)),"parabolic clock mismatch");
      assert(div(a,h)[0]*BigInt(k)===div(a,h)[1],"aspect ratio mismatch");
      clock++;
    }
    const rho=q(1,2), z=q(1,2), base=q(3,4);
    const f=pow(base,m),g=pow(base,n), dg=mul(q(-n),pow(base,n-1));
    const az=mul(q(2),mul(rho,mul(pow(f,2),mul(g,dg))));
    const explicit=mul(q(-n),pow(base,2*m+2*n-1));
    assert(eq(az,explicit)&&az[0]<0n,"nonzero pressure compatibility obstruction");
    pressure++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",profile_fixtures:profiles,anisotropic_energy_clock_fixtures:clock,axial_pressure_curl_fixtures:pressure,scope:"rational profile integrals and algebra, not time-dependent NS solution or theorem prover",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
