// Exact integer factors of regularized critical velocity change g=sqrt(2/3)*(|u|²+eps²)^1/4 u.
// Multiplying quadratic forms by 6*a^3 (a=sqrt(|u|²+eps²)) removes denominators.
// This regression is not the analytic proof; the displayed expressions are identities.
let count=0;
for(let i=1n;i<=256n;i++){
  const a=1n+i%17n, r2=(i*i+11n*i)%(a*a+1n);
  const V=1n+(7n*i)%31n, s2=(13n*i*i)%(r2*V+1n);
  const gradient=4n*a**4n*V+4n*a*a*s2+r2*s2;
  const curvature=2n*a*a*r2*V+4n*a*a*s2-3n*r2*s2;
  const hessian=2n*a*a*(2n*a*a+r2)*V+2n*(4n*a*a-r2)*s2;
  if(gradient+curvature!==hessian||gradient<0n||curvature<0n)throw Error('regularized identity');
  count++;
}
console.log(JSON.stringify({exact_integer_checks:count,residual:0}));
