// Exact dyadic count, record-weight powers and Stieltjes primitive checks.
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero den');if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,R(-b[0],b[1])),inv=a=>R(a[1],a[0]);
const le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];let checks=0;
for(let n=0;n<128;n++){
 let k=1n<<BigInt(n%60),N=96,sumNumer=0n,denom=1n<<BigInt(2*N);
 for(let j=0;j<N;j++){let v=k*k*(1n<<BigInt(2*(N-j)));sumNumer+=v<denom?v:denom;}
 if(sumNumer>BigInt(n%60+2)*denom)throw Error('dyadic');
 checks++;
 for(let L=0;L<16;L++){const a=BigInt(1+L);if(a>a*a*a)throw Error('power');checks++;}
 let L=R(n%7,11),start=L,sum=R(0);
 for(let j=0;j<16;j++){let next=add(L,R((n+j)%13, j+1));let interval=sub(inv(add(R(1),L)),inv(add(R(1),next)));if(!le(R(0),interval))throw Error('signed primitive');sum=add(sum,interval);L=next;checks++;}
 if(!eq(sum,sub(inv(add(R(1),start)),inv(add(R(1),L))))||!le(sum,R(1)))throw Error('telescoping');checks+=2;
}
const result=checks;
console.log(result+' exact regressions');
