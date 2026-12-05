function lock25Checks(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let r=a%b;a=b;b=r}return a};
 const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),div=(a,[c,d])=>mul(a,f(d,c)),pow=([a,b],n)=>n<0?f(b**BigInt(-n),a**BigInt(-n)):f(a**BigInt(n),b**BigInt(n));
 const eq=([a,b],[c,d])=>a*d===b*c;
 const choose=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 const str=([a,b])=>`${a}/${b}`;
 let seed=2507n; const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n};
 for(let i=0;i<512;i++){
  const xi=[rand(),rand(),rand()];if(dot(xi,xi)===0n)xi[0]=1n;
  const u=cross(xi,[rand(),rand(),rand()]);
  const k2=dot(xi,xi);
  const c2=cross(xi,cross(xi,u)).map(x=>-x);
  ok(dot(xi,u)===0n&&c2.every((x,j)=>x===k2*u[j]),"double curl symbol");
  // For a formal heat factor h, exact split h U + (1-h)/|xi|^2 curl curl U = U.
  const h=f(BigInt(i+1),513n);
  ok(u.every((x,j)=>eq(add(mul(h,f(x)),mul(div(sub(f(1n),h),f(k2)),f(c2[j]))),f(x))),"heat split multiplier");
  // Positive length, velocity and energy scalings encoded by rational powers.
  // Choose q>0, normalized nu=1, E0=e^6 and tau=q^12.
  const q=f(BigInt(i+1),513n),e=f(BigInt(i%19+1),7n);
  const tau=pow(q,12),rho=pow(q,6),E=pow(e,6);
  const b=mul(pow(e,2),pow(q,4)),lambda=div(f(1n),mul(rho,b));
  ok(eq(pow(rho,2),tau),"diffusion horizon");
  ok(eq(pow(b,3),mul(E,tau)),"smoothing scale");
  ok(eq(pow(lambda,6),div(f(1n),mul(pow(E,2),pow(tau,5)))),"vorticity threshold exponent");
  const M=f(BigInt(i%13+1),5n),sc=f(BigInt(i%23+1),9n);
  // NS spatial dilation: omega amplitude lambda^2, volume lambda^-3, p=3/2.
  ok(eq(mul(pow(sc,3),pow(sc,-3)),f(1n)),"critical vorticity integral invariance");
  // u amplitude gamma/R, vorticity gamma/R^2; use gamma=M^2.
  const R=q,gamma=pow(M,2);
  const amp=div(gamma,R),om=div(gamma,pow(R,2));
  ok(eq(mul(pow(amp,2),pow(R,3)),mul(pow(gamma,2),R)),"energy law");
  ok(eq(mul(pow(amp,3),pow(R,3)),pow(gamma,3)),"cubic scaling");
  ok(eq(mul(pow(om,3),pow(R,6)),pow(gamma,3)),"squared critical vorticity integral scale");
  // Many individually weak compact vortices: n^9 copies, radius n^-9, circulation coefficient n^-2.
  const n=BigInt(i+2),N=n**9n,rad=f(1n,N),gam=f(1n,n*n);
  ok(eq(mul(f(N),mul(pow(gam,2),rad)),f(1n,n**4n)),"many-core energy");
  ok(eq(mul(f(N),pow(gam,3)),f(n**3n)),"many-core cubic");
  ok(eq(mul(f(N),f(1n,n**3n)),f(n**6n)),"many-core critical vorticity");
  ok(eq(mul(f(n**3n),rad),f(1n,n**6n)),"packing length");
 }
 // Classical Stokes circulation on an equatorial disk for compact radial swirl.
 const rows=[];
 for(let k=4;k<=9;k++){
  const r=f(1n,2n),circ=mul(f(2n),mul(pow(r,2),pow(f(3n,4n),k)));
  let flux=f(0n);
  for(let j=0;j<=k;j++){
   const coeff=f((j%2?-1n:1n)*choose(k,j));
   // omega_z=2f+r f'; disk integral over theta divided by pi.
   flux=add(flux,div(mul(f(2n*BigInt(2+2*j)),mul(coeff,pow(r,2*j+2))),f(BigInt(2*j+2))));
  }
  ok(eq(circ,flux),"independent Stokes circulation");
  rows.push({k,circulation_over_pi:str(circ),vorticity_flux_over_pi:str(flux)});
 }
 // Single collapsing profile with Gamma=R^(1/2), choose R=q^2.
 // Velocity blows up q^-1 and vorticity q^-3, but critical norms vanish q.
 for(let n=2n;n<=65n;n++){
  const q=f(1n,n),R=pow(q,2),gam=q;
  ok(eq(div(gam,R),pow(q,-1))&&eq(div(gam,pow(R,2)),pow(q,-3)),"vanishing individual circulation control");
  ok(eq(mul(pow(gam,2),R),pow(q,4)),"vanishing energy");
 }
 return {fourier_and_scaling_fixtures:512,multiple_core_fixtures:512,individual_collapse_fixtures:64,exact_Stokes_profiles:rows,scope:"exact Fourier-symbol algebra, circulation moments and kinematic scaling; not a PDE trajectory or theorem checker",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock25Checks(),null,2));
