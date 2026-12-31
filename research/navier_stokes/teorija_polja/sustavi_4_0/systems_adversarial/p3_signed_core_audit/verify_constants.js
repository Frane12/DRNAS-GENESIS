// Exact independent checks for PDF (1)-(6). Machin pi and atanh log(2).
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return[a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), sub=(a,b)=>add(a,F(-b[0],b[1])), div=(a,b)=>mul(a,F(b[1],b[0])), pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)), cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
function atanBounds(n,N){let z=F(0);for(let i=0;i<N;i++)z=add(z,F(i%2?-1:1,BigInt(2*i+1)*BigInt(n)**BigInt(2*i+1)));const next=F(N%2?-1:1,BigInt(2*N+1)*BigInt(n)**BigInt(2*N+1));const zz=add(z,next);return cmp(z,zz)<0?[z,zz]:[zz,z]}
const p5=atanBounds(5,32),p239=atanBounds(239,16),piL=sub(mul(F(16),p5[0]),mul(F(4),p239[1])),piU=sub(mul(F(16),p5[1]),mul(F(4),p239[0]));
let lnL=F(0);const N=48;for(let i=0;i<N;i++)lnL=add(lnL,F(2,BigInt(2*i+1)*3n**BigInt(2*i+1)));const lnU=add(lnL,mul(F(9,8),F(2,BigInt(2*N+1)*3n**BigInt(2*N+1))));
const l=F(557806,1000000),A=sub(F(2),mul(F(9,4),pow(l,2))),B=sub(mul(F(5,2),add(F(1),l)),A);
function r54(pi){return div(mul(mul(pow(F(2),138),pow(mul(A,B),27)),pow(pi,24)),mul(pow(F(3),27),pow(F(40),5)))}
function c12(pi,ln){return div(mul(mul(mul(pow(ln,12),pow(pi,24)),pow(F(11),33)),pow(F(105),4)),mul(mul(pow(F(12),12),pow(F(3),6)),pow(F(7),21)))}
const dec=s=>F(BigInt(s.replace('.','')),10n**BigInt(s.split('.')[1].length));
function check(label,lo,hi,p,L,U){return {label,lo,hi,lowerPass:cmp(pow(dec(lo),p),L)<0,upperPass:cmp(U,pow(dec(hi),p))<0}}
function r522(pi){return div(mul(mul(pow(F(2),1334),pow(mul(A,B),261)),pow(pi,232)),mul(mul(pow(F(3),261),pow(F(39,10),98)),pow(F(5,2),49)))}
const results=[check('R improved p=49/10','7.3682','7.3684',522,r522(piL),r522(piU)),check('R', '7.36796917047016','7.36796917047018',54,r54(piL),r54(piU)),check('cstar','37.67223733893314','37.67223733893318',12,c12(piL,lnL),c12(piU,lnU)),check('cstar tighter','37.67223733893315','37.67223733893317',12,c12(piL,lnL),c12(piU,lnU))];console.log(JSON.stringify(results,null,2));
