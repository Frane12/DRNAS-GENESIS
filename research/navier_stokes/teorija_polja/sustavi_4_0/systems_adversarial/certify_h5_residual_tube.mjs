// Exact rational H^5 tube propagation; validated input bounds are external premises.
// Standard unscaled R3 H^5 norm, C5=6; different domain or norm requires own constant.
// No numeric DNS claims are made by this gate.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const R=(x,d=1n)=>{if(Array.isArray(x))return R(x[0],x[1]);let n=BigInt(x);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const add=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const mul=(x,y)=>R(x[0]*y[0],x[1]*y[1]);
const div=(x,y)=>R(x[0]*y[1],x[1]*y[0]);
const neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),gt=(x,y)=>x[0]*y[1]>y[0]*x[1],ceil=x=>(x[0]+x[1]-1n)/x[1],str=x=>x[0]+"/"+x[1];
export function gate(input){const nu=R(input.nu),C=R(input.C??6),delta=R(input.delta);let E=R(input.initialError);if(!gt(nu,R(0))||!gt(C,R(0))||!gt(delta,R(0))||gt(R(0),E))throw Error("bad inputs");if(!gt(delta,E))return {status:"UNCERTIFIED",reason:"initial ball exceeds barrier",bound:str(E)};
let cuts=0n;for(const row of input.intervals){const W=R(row.W),rho=R(row.rho),dt=R(row.dt);if(gt(R(0),W)||gt(R(0),rho)||!gt(dt,R(0)))throw Error("bad cell");const b=add(mul(R(2),W),delta),a=div(mul(mul(C,C),mul(b,b)),mul(R(2),nu));const n0=ceil(mul(R(2),mul(a,dt))),n=n0>1n?n0:1n,h=div(dt,R(n));const den=sub(R(1),mul(a,h));if(!gt(den,R(0)))throw Error("subdivision");if(E[0]===0n&&rho[0]===0n){cuts+=n;continue;}if(n>100000n)return {status:"UNCERTIFIED",reason:"arithmetic limit; subdivide inputs",bound:str(E),cuts:String(cuts)};for(let i=0n;i<n;i++){E=div(add(E,mul(rho,h)),den);cuts++;if(!gt(delta,E))return {status:"UNCERTIFIED",reason:"upper bound crosses barrier; not an NS impossibility proof",bound:str(E),cuts:String(cuts)};}}
return {status:"CERTIFIED",bound:str(E),cuts:String(cuts)};}

// Gate controls: actual zero reference, and two arithmetic regression fixtures.
const good=gate({nu:1,C:6,delta:[1,10],initialError:[1,100],intervals:[{dt:1,W:0,rho:0}]});
const exact=gate({nu:1,C:6,delta:[1,10],initialError:0,intervals:[{dt:1,W:1,rho:0}]});
const bad=gate({nu:1,C:6,delta:[1,10],initialError:[1,100],intervals:[{dt:1,W:0,rho:1}]});
if(good.status!=="CERTIFIED"||exact.status!=="CERTIFIED"||bad.status!=="UNCERTIFIED")throw Error("regression");
const out={zeroReferenceSmallH5Ball:good,zeroErrorArithmetic:exact,largeResidualArithmetic:bad};
console.log(JSON.stringify(out,null,2));
