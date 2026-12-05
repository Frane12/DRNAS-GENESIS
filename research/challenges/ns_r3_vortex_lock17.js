function lock17Checks(){
  function ok(x,m){if(!x)throw Error(m)}
  const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let r=a%b;a=b;b=r}return a};
  const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
  const add=([a,b],[c,d])=>f(a*d+b*c,b*d), mul=([a,b],[c,d])=>f(a*c,b*d);
  const div=(a,[c,d])=>mul(a,f(d,c)), sub=(a,[c,d])=>add(a,[-c,d]);
  const eq=([a,b],[c,d])=>a*d===b*c,le=([a,b],[c,d])=>a*d<=b*c;
  let bins=0,threshold=0,budget=0,duty=0,adverse=0;
  let low=f(0n),lower=f(0n);
  for(let j=0;j<128;j++){
    const n=2n**BigInt(j),h=f(1n,n*n), hnext=div(h,f(4n)),sqrtH=f(1n,n),G=div(f(1n),mul(f(2n),h)),L2=div(G,sqrtH);
    // dimensionless ledger H(t)=sqrt(1-t), gamma=1/2.
    ok(eq(mul(L2,sqrtH),G),"adaptive threshold");threshold++;
    const dt=sub(mul(h,h),mul(hnext,hnext));
    ok(eq(dt,mul(f(15n,16n),mul(h,h))),"exact dyadic time");bins++;
    // Integral L^2 dt = integral H^-1/2 (-dH) = 2(sqrt(H_j)-sqrt(H_{j+1})).
    const lowBin=mul(f(2n),sub(sqrtH,div(sqrtH,f(2n))));
    low=add(low,lowBin);
    ok(eq(low,sub(f(2n),f(1n,n))),"summable slow-source budget");budget++;
    ok(le(dt,mul(h,sqrtH)),"shrinking duty window");duty++;
    // W=1+log(1/H), W'=2G^2. log 4 < 2, so 1+W <= 2j+4.
    const minG2dt=mul(mul(G,G),dt);
    ok(eq(minG2dt,f(15n,64n)),"nonvanishing power lower bound");
    lower=add(lower,div(minG2dt,f(BigInt(2*j+4))));
    adverse++;
  }
  ok(le(low,f(2n)),"finite total low-speed integral");
  ok(le(f(1n,10n),lower),"nontrivial cumulative lower bound");
  // Holder exponents: 1/(9/4)=1/3+1/9; 1=1/9+2/(9/4).
  ok(eq(f(4n,9n),add(f(1n,3n),f(1n,9n))),"high tensor interpolation");
  ok(eq(f(1n),add(f(1n,9n),f(8n,9n))),"weighted pressure pairing");
  // Young: ab <= nu*b^2/4 + a^2/nu.
  for(let a=1n;a<=64n;a++)for(let b=1n;b<=8n;b++){
    const nu=1n+(a%7n);
    ok(4n*a*a+nu*nu*b*b-4n*nu*a*b===(2n*a-nu*b)**2n,"Young square");
  }
  return {dyadic_bins:bins,adaptive_threshold_checks:threshold,low_budget_checks:budget,duty_checks:duty,adverse_power_checks:adverse,holder_index_checks:2,young_square_checks:512,scope:"exact scalar ledger and inequality algebra only; no NS simulation, pressure solve or native SAT",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock17Checks(),null,2));
