// Exact rational test of the improved p3 threshold.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return[a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), sub=(a,b)=>add(a,F(-b[0],b[1])), div=(a,b)=>mul(a,F(b[1],b[0])), pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)), cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
function atanBounds(n,N){let z=F(0);for(let i=0;i<N;i++)z=add(z,F(i%2?-1:1,BigInt(2*i+1)*BigInt(n)**BigInt(2*i+1)));const next=F(N%2?-1:1,BigInt(2*N+1)*BigInt(n)**BigInt(2*N+1));const zz=add(z,next);return cmp(z,zz)<0?[z,zz]:[zz,z]}
const p5=atanBounds(5,32),p239=atanBounds(239,16),piL=sub(mul(F(16),p5[0]),mul(F(4),p239[1])),piU=sub(mul(F(16),p5[1]),mul(F(4),p239[0]));
const den=10n**36n, sqL=F(1414213562373095048801688724209698078n,den),sqU=add(sqL,F(1,den));if(cmp(pow(sqL,2),F(2))>=0||cmp(pow(sqU,2),F(2))<=0)throw Error('sqrt bracket');
function r18(l,pi,sq){const A=sub(F(2),mul(F(9,4),pow(l,2))),B=sub(mul(F(5,2),add(F(1),l)),A);
return div(mul(mul(mul(pow(F(4,3),18),pow(mul(A,B),9)),pow(F(3),9)),pow(pi,12)),mul(mul(mul(pow(F(2),12),pow(F(2,3),16)),pow(F(4),4)),mul(pow(add(F(1),sq),8),F(2,75))))}
function test(label,l,lo,hi){const L=r18(l,piL,sqU),U=r18(l,piU,sqL);return{label,lower:lo,upper:hi,lowerPass:cmp(pow(F(BigInt(lo.replace('.','')),10n**BigInt(lo.split('.')[1].length)),18),L)<0,upperPass:cmp(U,pow(F(BigInt(hi.replace('.','')),10n**BigInt(hi.split('.')[1].length)),18))<0}}
const results=[test('original',F(5,9),'4.99219981990384','4.99219981990385'),test('PDF improved',F(279,500),'4.99225727745505','4.99225727745506'),test('rational lambda near optimum',F(557806,1000000),'4.99225771089','4.99225771090')];console.log(JSON.stringify(results,null,2));
