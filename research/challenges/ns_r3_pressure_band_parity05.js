"use strict";
function replay(){
  "use strict";
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const add=(a,b)=>a.map((v,i)=>v+b[i]), sub=(a,b)=>a.map((v,i)=>v-b[i]), mul=(k,a)=>a.map(v=>k*v), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n), eq=(a,b)=>a.every((v,i)=>v===b[i]);
  // d^3 times 4*pi*r^4 Newton third derivative contraction.
  const T=(N,d,a,b)=>add(mul(3n*d*d,add(add(mul(dot(N,a),b),mul(dot(N,b),a)),mul(dot(a,b),N))),mul(-15n*dot(N,a)*dot(N,b),N));
  let seed=250606n;
  const rand=()=>{seed=(1664525n*seed+1013904223n)%4294967296n;return seed%41n-20n};
  const v=()=>[rand(),rand(),rand()];
  const dirs=[[[1n,0n,0n],1n],[[3n,4n,0n],5n],[[2n,3n,6n],7n],[[0n,-5n,12n],13n]];
  let parity=0,bounds=0,constant=0,adverse=0;
  for(const [N,d] of dirs){
    assert(dot(N,N)===d*d,"unit direction");
    for(let i=0;i<512;i++){
      const a=v(),b=v(),U=v();
      assert(eq(sub(T(N,d,a,a),T(N,d,b,b)),T(N,d,sub(a,b),add(a,b))),"parity");
      parity++;
      const x=T(N,d,a,b);
      assert(dot(x,x)<=36n*d**6n*dot(a,a)*dot(b,b),"sharp bilinear kernel");
      bounds++;
      const uminus=add(U,a),uplus=add(U,b);
      assert(eq(T(N,d,sub(uminus,uplus),sub(add(uminus,uplus),mul(2n,U))),T(N,d,sub(a,b),add(a,b))),"constant offset");
      constant++;
      assert(eq(T(N,d,mul(2n,a),[0n,0n,0n]),[0n,0n,0n]),"affine cancellation");
    }
  }
  const e=[1n,0n,0n];
  assert(dot(T(e,1n,e,e),T(e,1n,e,e))===36n,"sharp endpoint");
  assert(dot(T(e,1n,e,e),T(e,1n,e,e))>25n,"reject subsharp constant 5");adverse++;
  assert(!eq(T(e,1n,e,e),[0n,0n,0n]),"reject one-sided affine cancellation");adverse++;
  // Independent exact radial moments: expand chi(r-1), then integrate monomials.
  const abs=x=>x<0n?-x:x;
  const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n};
  const F=(n,d=1n)=>{if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
  const fadd=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
  const fmul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
  const feq=(a,b)=>a[0]*b[1]===b[0]*a[1];
  const choose=(n,k)=>{let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c};
  const q=[1n,0n,0n,0n,-35n,84n,-70n,20n],p=Array(8).fill(0n);
  for(let n=0;n<q.length;n++)for(let k=0;k<=n;k++)p[k]+=q[n]*choose(n,k)*((-1n)**BigInt(n-k));
  const coef=m=>fadd(F(m*(m-2n)*(m-4n),35n),F(m*(m-2n),15n));
  let moment=F(1n,2n),kernel=fmul(coef(-1n),F(1n,2n));
  const inner=kernel;
  for(let k=0;k<8;k++){
    const m=BigInt(k)-1n, integ=F(p[k]*(2n**(m+3n)-1n),m+3n);
    moment=fadd(moment,integ);kernel=fadd(kernel,fmul(coef(m),integ));
  }
  assert(feq(moment,F(41n,36n)),"cutoff mass");
  assert(feq(kernel,F(-41n,18n)),"kernel moment");
  assert(feq(fmul(F(-2n),kernel),F(41n,9n)),"local mixed field pressure gradient");
  assert(!feq(inner,kernel),"reject dropping annulus derivatives");adverse++;
  // Far coefficient: E0^(5/3) a^(2/3) d R^-4 L^-4/3
  // R=(E0/nu^2)*(L E0/nu^3)^(-1/3)*a^(1/6)*d^(1/4).
  // Store all exponents in twelfths in order (E0,nu,L,a,d).
  const R=[8, -12, -4, 2, 3], far=[20,0,-16,8,12];
  const exponent=far.map((v,i)=>v-4*R[i]);
  assert(exponent.join(",")==="-12,48,0,0,0","normalization nu^4/E0");
  assert(far.map((v,i)=>v-4*(i===2?R[i]-1:R[i]))[2]>0,"reject over-aggressive smaller radius");adverse++;
  // Standard NS dilation: j~s^2, dx~s^-3, K~s^4, dz~s^-3, each increment~s, dt~s^-2.
  assert(2-3+4-3+1+1-2===0,"scale invariance");
  const report={status:"PASS",parity,bilinear_bounds:bounds,offset_invariance:constant,affine_controls:parity,adverse_controls:adverse,cutoff_mass:"41/36",mixed_field_gradient_coefficient:"41/9",normalized_far_coefficient:"nu^4/E0",scope:"arithmetic pre-admission only; no PDE trajectory or native experiment",native_CORE:"NOT_RUN",analytic_review:"PENDING",universal_regularity:"UNKNOWN"};
  return report;
}
console.log(JSON.stringify(replay()));
