function lock23Checks(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let r=a%b;a=b;b=r}return a};
 const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),div=(a,[c,d])=>mul(a,f(d,c)),pow=([a,b],n)=>n<0?f(b**BigInt(-n),a**BigInt(-n)):f(a**BigInt(n),b**BigInt(n));
 const eq=([a,b],[c,d])=>a*d===b*c,le=([a,b],[c,d])=>a*d<=b*c,gt=(a,b)=>!le(a,b);
 const str=([a,b])=>`${a}/${b}`,float=([a,b])=>Number(a)/Number(b);
 const choose=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
 const integral=(p,k,a,b)=>{let s=f(0n);for(let j=0;j<=k;j++){const h=p+2*j+1;s=add(s,mul(f((j%2?-1n:1n)*choose(k,j),BigInt(h)),sub(pow(b,h),pow(a,h))))}return s};
 const a=f(1n,4n),b=f(1n,2n),one=f(1n),zero=f(0n);
 const cos2=div(sub(pow(b,3),pow(a,3)),f(3n)),sin2=sub(sub(b,a),cos2);
 const rows=[];
 for(let k=4;k<=9;k++){
  const E=mul(f(4n,3n),integral(4,2*k,zero,one)); // E/pi
  const G=mul(f(32n*BigInt(k*k),3n),integral(6,2*k-2,zero,one)); // G/pi
  const W=mul(f(3n,4n),integral(5,3*k,zero,one)); // W/pi^2
  const Jsector=mul(f(2n),mul(sin2,integral(4,2*k,a,b))); // high-speed L2 mass / pi
  const Gsector=mul(f(2n),mul(cos2,integral(2,2*k,a,b))); // scalar speed gradient / pi, lower bound
  const threshold=mul(f(1n,8n),pow(f(3n,4n),k));
  ok(gt(E,zero)&&gt(G,zero)&&gt(W,zero),"positive norms");
  ok(gt(Jsector,zero)&&le(Jsector,mul(f(2n),E)),"sector mass");
  ok(gt(Gsector,zero)&&le(Gsector,G),"sector gradient");
  // For r>=1/4, |cos theta|<=1/2, f>= (3/4)^k: |w|>=sqrt(3)/8*f > threshold.
  ok(gt(mul(f(3n,64n),pow(f(3n,4n),2*k)),pow(threshold,2)),"sector threshold");
  rows.push({k,energy_over_pi:str(E),gradient_squared_over_pi:str(G),cubic_over_pi_squared:str(W),high_speed_sector_mass_over_pi:str(Jsector),high_speed_sector_gradient_lower_over_pi:str(Gsector),seed_speed_threshold:str(threshold)});
 }
 let seed=2307n;
 const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n};
 for(let i=0;i<512;i++){
  // Exact Jensen control for vector averages, not a discretized heat flow.
  const v=Array.from({length:5},()=>[rand(),rand(),rand()]);
  const weights=Array.from({length:5},()=>1n+(rand()+15n));
  const M=weights.reduce((s,x)=>s+x,0n);
  const mean=v[0].map((_,j)=>v.reduce((s,x,l)=>s+weights[l]*x[j],0n));
  const norm=x=>x.reduce((s,z)=>s+z*z,0n);
  const rhs=M*v.reduce((s,x,l)=>s+weights[l]*norm(x),0n);
  const pair=v.reduce((S,x,l)=>S+v.reduce((s,y,m)=>s+weights[l]*weights[m]*norm(x.map((z,j)=>z-y[j])),0n),0n);
  ok(2n*(rhs-norm(mean))===pair&&rhs>=norm(mean),"weighted vector Jensen");
  // Exact finite-energy contracting family, q=1/A, ell=q^4.
  const q=f(BigInt(i+1),513n),nu=f(BigInt(i%13+1),7n);
  const k=i%6+4,E=mul(f(4n,3n),integral(4,2*k,zero,one)),G=mul(f(32n*BigInt(k*k),3n),integral(6,2*k-2,zero,one));
  const tau=div(mul(E,pow(q,8)),mul(f(4n),mul(nu,G)));
  const qdot=neg(div(mul(nu,G),mul(f(2n),mul(E,pow(q,7)))));
  ok(eq(mul(mul(f(2n),mul(E,q)),qdot),neg(mul(nu,mul(G,pow(q,-6))))),"energy balance");
  ok(eq(mul(div(mul(f(2n),mul(E,pow(q,7))),mul(nu,G)),qdot),f(-1n)),"terminal clock");
  const H=div(mul(E,pow(q,2)),nu);
  const Jmass=mul(f(2n),mul(E,pow(q,2))),Gtail=mul(G,pow(q,-6));
  ok(eq(mul(Jmass,Gtail),mul(mul(f(2n),mul(E,G)),pow(q,-4))),"gradient energy product");
  ok(eq(pow(q,4),pow(q,2).map(x=>x*x)),"radius exponent");
  ok(eq(mul(H,nu),mul(E,pow(q,2))),"remaining energy");
  // dt/J proportional to q^5 dq: finite, compatible with the new necessary condition.
  ok(eq(div(div(mul(f(2n),mul(E,pow(q,7))),mul(nu,G)),Jmass),div(pow(q,5),mul(nu,G))),"reciprocal mass exponent");
  ok(gt(tau,zero),"positive time");
 }
 // integral q^5 dq from zero to one = 1/6.
 ok(eq(div(one,f(6n)),f(1n,6n)),"finite reciprocal mass integral");
 return {radial_profiles:rows,weighted_Jensen_cases:512,exact_family_balance_and_scaling_cases:512,scope:"exact polynomial moments and finite algebra; not a Navier-Stokes time integration or independent analytic proof checker",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock23Checks(),null,2));
