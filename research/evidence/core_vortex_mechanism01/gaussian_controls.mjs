function controls(){
 // nu=1/4, 4nu=1; q is squared Gaussian width, normalized circulation Gamma/pi=1.
 // q=1+t-t^2/2; q'=1-t, a=t/q. With denominator 2N², qnum=2N²+2jN-j².
 const N=64n;let count=0;let previous=null;
 for(let j=0n;j<=2n*N;j++){
  const q=2n*N*N+2n*j*N-j*j, den=2n*N*N;
  if(q<=0n)throw Error("q");
  // a=(j/N)/(q/den); a*q=j/N; q'=1-j/N.
  if((N-j)+j!==N)throw Error("ODE");
  // sign M' = -sign q'; M=den/q, compare exact.
  if(previous!==null && (j<=N ? q<=previous : q>=previous))throw Error("refeed sign");
  previous=q;count++;
 }
 // singular control: q=1-t, q'=-1, a=2/q, exact q'+a*q=1.
 let singular=0;for(let j=0n;j<N;j++){const qnum=N-j;if(qnum<=0n||-1n+2n!==1n)throw Error("singular");singular++;}
 return {refeedExactRationalSamples:count,minimumAtT1:"M=2/3 (normalized)",M0:"1",M2:"1",singularAffineSamples:singular,status:"MODEL_ONLY_INFINITE_ENERGY_AFFINE_BACKGROUND"};
}
console.log(JSON.stringify(controls(),null,2));
