"use strict";
function audit(){
const check=(x,m)=>{if(!x)throw Error(m)};
let young=0,controls=0;
for(let n=1n;n<=6n;n++)for(let b=0n;b<=8n;b++)for(let w=0n;w<=8n;w++)for(let q=0n;q<=8n;q++){
check(4n*n*b*w*q-4n*n*n*q*q<=b*b*w*w,"Young square");young++;
}
// delta=2m/n, beta=(n+m)/n, p0=m/(2n), and s=k^n-1.
// beta+2p0=1+delta, and (1+s)^(-beta)<=1/(1+s).
for(let n=1n;n<=8n;n++)for(let m=1n;m<=8n;m++)for(let k=1n;k<=8n;k++){
const u=k**n,v=k**(n+m);
check(v>=u,"decay comparison");
check((n+m)*v*u+m*u*u<=(n+2n*m)*v*u,"axial negative control");
// choose p0 W0=(beta+1)^2. Test (pW)^2 >= (beta+1/2)^3.
check(8n*(2n*n+m)**4n>=n*(3n*n+2n*m)**3n,"anisotropic negative control C2=1");
controls++;
}
for(const [v,t,z,p,b] of [[2,0,3,1,1],[-1,1,-2,-2,-1]]){
check(t+2*z-3*v===0,"W dimension");
check(v+t+p-z===0,"p dimension");
check(t+2*b-v===0,"K dimension");
}
return {status:"PASS",young_square_fixtures:young,scalar_negative_controls:controls,dimension_checks:6,scope:"arithmetic replay only; analytic proof in companion note; no PDE trajectory",native_CORE:"NOT_RUN",independent_continuum_review:"PENDING",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit()));
