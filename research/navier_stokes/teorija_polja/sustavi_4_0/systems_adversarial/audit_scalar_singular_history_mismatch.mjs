// Exact rational gates for a scalar-admissible but full-NS-incompatible history.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return[n/g,d/g]};
const a=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),m=(x,y)=>R(x[0]*y[0],x[1]*y[1]),v=(x,y)=>R(x[0]*y[1],x[1]*y[0]),neg=x=>R(-x[0],x[1]),s=(x,y)=>a(x,neg(y)),gt=(x,y)=>x[0]*y[1]>y[0]*x[1],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],pow=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n));
const ell2=R(2,9),Af=R(11,9),df=R(14,9),C=a(Af,R(1)),ratioP4P=R(26,9),ratioP4A=v(ratioP4P,Af),V=R(2,9);
const P4lower=v(m(m(pow(R(32,27),4),pow(R(8,27),2)),pow(ell2,9)),m(pow(R(7,4),6),pow(R(22,7),3)));
const alpha4lower=v(m(pow(ell2,5),pow(R(1,12),4)),m(pow(R(7,4),2),pow(R(22,7),3)));
const ratioLower=v(m(R(640,1701),R(54,100)),R(3,20));
const checks={P_lower:gt(P4lower,pow(R(1,300),4)),alpha_lower:gt(alpha4lower,pow(R(1,500),4)),stretch_mismatch_ratio:gt(ratioLower,R(4,3)),c_bound:gt(R(8,27),pow(R(54,100),2)),root_bracket:gt(R(65),pow(R(8),2))&&gt(pow(R(82,10),2),R(65)),exp_07_gt2:gt(a(a(a(R(1),R(7,10)),R(49,200)),R(343,6000)),R(2)),peak_constant_cancel:eq(a(s(df,m(R(5,2),Af)),R(3,2)),R(0)),spectral_constant_cancel:eq(V,s(Af,R(1))),spectral_factor:eq(s(R(2),ratioP4A),R(-4,11)),R0_growth:gt(R(1000,300),C),R0_peak:gt(R(1000,500),df),R0_spectral:gt(m(R(1000,300),s(ratioP4A,R(1))),V)};
if(!Object.values(checks).every(Boolean))throw Error("gate");
console.log(JSON.stringify({checks,allPASS:true,peakMismatchLower:"R/1500",spectralMismatch:"-4 R P_f / 11",scalarTail:"G6/L5/F4; energy and enstrophy exact; full residual nonzero"},null,2));
