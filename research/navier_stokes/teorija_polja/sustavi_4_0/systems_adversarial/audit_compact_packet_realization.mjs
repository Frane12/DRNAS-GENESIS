// Exact capacity audit for separated compact-packet construction.
// Uses ideal Gaussian moments, with strict margins that persist under C^m compact cutoffs.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g]};
const a=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),m=(x,y)=>R(x[0]*y[0],x[1]*y[1]),v=(x,y)=>R(x[0]*y[1],x[1]*y[0]),neg=x=>R(-x[0],x[1]),s=(x,y)=>a(x,neg(y)),gt=(x,y)=>x[0]*y[1]>y[0]*x[1],ab=x=>x[0]<0n?neg(x):x;
const U=m(R(7,4),R(9,4)),Z=m(R(63,8),R(3)),A=m(R(693,16),R(6)),M6=m(R(9009,32),R(18));
const V=s(v(M6,A),v(A,Z)),z2u=v(m(Z,Z),U);
const targets=[neg(A),R(0),v(A,R(2)),A,a(A,v(z2u,R(2))),a(A,z2u),m(R(2),a(A,z2u))];
const Fs=[neg(V),R(0),v(V,R(2)),V,m(R(2),V)],B=R(2000),clo=R(544,1000),chi=R(545,1000),c2=R(8,27);
if(!gt(c2,m(clo,clo))||!gt(m(chi,chi),c2)||!gt(V,R(0)))throw Error("root or variance");
let max1=R(0),max2=R(0),cells=[];
for(let g=0;g<7;g++)for(let f=0;f<5;f++){
 const p4=m(A,a(v(targets[g],Z),Fs[f]));let rows=[];
 for(const c of [clo,chi]){const p2c=m(R(32,27),c),p4c=m(R(416,27),c);
  const c1=v(targets[g],m(B,p2c)),c2=v(p4,m(B,p4c)),d1=v(s(m(R(4),c1),c2),R(3)),d2=v(s(c2,c1),R(3));
  if(gt(ab(d1),max1))max1=ab(d1);if(gt(ab(d2),max2))max2=ab(d2);
  if(!gt(R(3,4),ab(d1))||!gt(R(1,8),ab(d2)))throw Error("capacity");
  rows.push({d1:Number(d1[0])/Number(d1[1]),d2:Number(d2[0])/Number(d2[1])});
 }
 cells.push({g,f,limitEndpoints:rows});
}
if(!gt(R(3,2),m(R(122,100),R(122,100)))||!gt(m(R(71,100),R(71,100)),R(1,2)))throw Error("D(1/2) bracket");
const dLower=s(m(R(3,2),R(122,100)),m(R(1,2),R(71,100)));if(!gt(dLower,R(7,5)))throw Error("range");
console.log(JSON.stringify({gate:"all 35 target pairs strictly interior for Gaussian limit; compact cutoffs preserve margin",B_over_nu:2000,capacity1Bound:"3/4",capacity2Bound:"1/8",rangeLower:"7/5",max1:Number(max1[0])/Number(max1[1]),max2:Number(max2[0])/Number(max2[1]),cells},null,2));
