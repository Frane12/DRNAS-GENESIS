"use strict";
// Exact finite checks, not a continuum theorem checker.
function exactAudit(){
 const require=(ok,label)=>{if(!ok)throw Error(label)};
 let masks=0,thresholds=0,scales=0,sharp=0;
 // Each mask is a union of cells of length 1/n on [-1,1].
 // The integral of r^2 is W/(3 n^3), and its length k/n.
 for(let n=1;n<=7;n++){
   let weights=Array.from({length:2*n},(_,j)=>{let i=BigInt(j<n?n-1-j:j-n);return (i+1n)**3n-i**3n});
   for(let mask=0;mask<2**(2*n);mask++){
     let k=0n,W=0n;
     for(let j=0;j<2*n;j++)if(mask&(1<<j)){k++;W+=weights[j]}
     require(4n*W>=k**3n,"radial rearrangement");
     if(4n*W===k**3n)sharp++;
     masks++;
   }
 }
 // Exact harmonic-measure threshold: (1-delta^2)/(1+delta^2)>=1/2.
 for(let b=2n;b<=64n;b++)for(let a=1n;a<b;a++){
   let p=b*b-a*a,q=b*b+a*a;
   require((2n*p>=q)===(3n*a*a<=b*b),"threshold equivalence");
   thresholds++;
 }
 require(2n*3n>5n,"delta=1/2 strict harmonic measure");
 // Dimensionless normalization and integrated coefficient.
 // Let nu=v^2, L=m^2, d>=2; r=v/(4 d^2 m).
 // enstrophy/pi >= (L/d^2)^2*r^3/6.
 // multiply by 3/(4d^2 L) to obtain v^3/(512 d^12 m).
 for(let v=1n;v<=8n;v++)for(let m=1n;m<=16n;m++)for(let d=2n;d<=12n;d++){
   const L=m*m;
   const enNum=L**2n*v**3n, enDen=6n*d**4n*(4n*d*d*m)**3n;
   require(enNum*384n*d**10n===enDen*v**3n*m,"enstrophy coefficient");
   require(3n*enNum*512n*d**12n*m===4n*d*d*L*enDen*v**3n,"time integral coefficient");
   require(L*v*v*(64n*d**4n)===v*v*(8n*d*d*m)**2n,"width nondimensionalization");
   scales++;
 }
 return {status:"PASS",radial_masks:masks,sharp_radial_masks:sharp,harmonic_threshold_fixtures:thresholds,scale_fixtures:scales,scope:"exact finite arithmetic; no PDE trajectory or theorem checker",native_CORE:"NOT_RUN",analytic_review:"PENDING",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(exactAudit()));
