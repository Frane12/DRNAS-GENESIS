function lock20Checks() {
  let seed=2007n; const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%23n-11n};
  const ok=(x,m)=>{if(!x)throw Error(m)};
  const norm=A=>A.flat().reduce((s,x)=>s+x*x,0n);
  const stress=v=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>v.reduce((s,x)=>s+x[i]*x[j],0n)));
  const trace=A=>A[0][0]+A[1][1]+A[2][2];
  const dev3=A=>A.map((row,i)=>row.map((x,j)=>3n*x-(i===j?trace(A):0n)));
  const sub=(A,B)=>A.map((row,i)=>row.map((x,j)=>x-B[i][j]));
  const dot=(A,B)=>A.flat().reduce((s,x,i)=>s+x*B.flat()[i],0n);
  const flatNorm=v=>v.flat().reduce((s,x)=>s+x*x,0n);
  let algebra=0,scaling=0,temporal=0,obstructions=0;
  for(let i=1n;i<=512n;i++){
    const u=Array.from({length:5},()=>[rand(),rand(),rand()]);
    const v=Array.from({length:5},()=>[rand(),rand(),rand()]);
    const A=stress(u),B=stress(v),C=dev3(A),D=dev3(B);
    const M2=trace(A)+trace(B)+1n;
    ok(norm(C)<=9n*M2*M2&&norm(D)<=9n*M2*M2,"bounded test tensor");
    ok(norm(sub(C,D))<=9n*norm(sub(A,B)),"trace-free contraction");
    ok(norm(sub(A,B))<=2n*M2*flatNorm(sub(u,v)),"stress smoothing bound");
    ok(norm(C)-dot(C,D)===dot(C,sub(C,D)),"adaptive test identity");
    ok(dot(C,sub(C,D))**2n<=norm(C)*norm(sub(C,D)),"error control");
    algebra++;
    // Positive rational parameters R=r^2, E*=e^2, h, nu, and integrated physical gradient cost J.
    const r=i%17n+1n,e=i%13n+1n,h=i%19n+1n,nu=i%11n+1n,J=i%23n+1n;
    // mu*kappa = nu*h/R^2; Dbar = R^2*J/(h*E*); product = nu*J/E*.
    ok((nu*r)*(h*e)*(r**4n*J)*e**2n===nu*J*(e*r**5n*h*e**2n),"physical loss identity");
    scaling++;
    // epsilon=n^-70, sigma=n^-10, sqrt(epsilon)*sigma^-5/2=n^-10;
    // sqrt(epsilon)*sigma^-2=n^-15. Cost branch sigma=n^-14, exponent -2/5 gives n^28.
    const n=i%7n+2n;
    ok(n**25n*n**10n===n**35n&&n**20n*n**15n===n**35n,"bounded-gradient decay exponents");
    ok(n**35n===n**(14n*5n/2n)&&n**28n===n**(70n*2n/5n),"inverse-gradient exponent");
    temporal++;
    // Dimensionless scalar escape: epsilon=n^-5, Dbar=n^2, mu=n^-3, kappa=1.
    // Product loss=1/n -> 0 while Dbar=epsilon^-2/5. Not a PDE trajectory.
    ok(n**2n*n===n**3n&&n**2n===n**(5n*2n/5n),"vanishing-viscosity escape");
    obstructions++;
  }
  // An exactly isotropic nonzero stress has no trace-free signal.
  const iso=stress([[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]]);
  ok(trace(iso)===3n&&norm(dev3(iso))===0n,"isotropic zero detector");
  return {tensor_cases:algebra,scale_conversion_cases:scaling,decay_exponent_cases:temporal,scalar_escape_cases:obstructions,isotropic_control:1,scope:"exact finite tensor algebra and scalar exponent checks; not a numerical Navier-Stokes solution or proof verification",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock20Checks(),null,2));
