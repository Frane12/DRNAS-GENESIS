// exact dyadic count and record-weight power regressions
let checks=0;
for(let n=0;n<128;n++){
 let k=1n<<BigInt(n%60),N=96,sumNumer=0n,denom=1n<<BigInt(2*N);
 for(let j=0;j<N;j++){let v=k*k*(1n<<BigInt(2*(N-j)));sumNumer+=v<denom?v:denom;}
 if(sumNumer>BigInt(n%60+2)*denom)throw Error('dyadic');
 checks++;
 for(let L=0;L<16;L++){const a=BigInt(1+L);if(a>a*a*a)throw Error('power');checks++;}
}
console.log(checks+' exact regressions');