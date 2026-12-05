"use strict";
function exactAudit(){
  const check=(v,msg)=>{if(!v)throw Error(msg)};
  let band=0,sharp=0,source=0,far=0,normalized=0,negative=0;
  // B_L(m) = (min(2L,m)^2-L^2)_+/(2m), with zero extension.
  for(let L=1n;L<=64n;L++){
    for(let m=0n;m<=4n*L;m++){
      let a=m<L?L:m>2n*L?2n*L:m;
      let num=a*a-L*L, den=m===0n?1n:2n*m;
      // Independent integer integration: sum integrals of 2 lambda on unit intervals.
      let integral=0n;for(let j=L;j<a;j++)integral+=2n*j+1n;
      check(num===integral,"band integral");
      check(num>=0n && 8n*num<=3n*m*den && 4n*num<=3n*L*den,"band bounds");
      if(m===2n*L){check(8n*num===3n*m*den && 4n*num===3n*L*den,"sharp weight");sharp++}
      band++;
    }
  }
  for(let p=4n;p<=128n;p++){
    // exponent (2-2/p) beta -(2/3-2/p)
    let n=p-3n,d=3n*(p-1n);
    let num=(a,b)=>6n*(p-1n)*a-2n*(p-3n)*b;
    check(num(n,d)===0n,"source endpoint");
    check(num(n-1n,d)<0n,"subcritical source");source+=2;
    check(num(n+1n,d)>0n && num(1n,3n)>0n,"reject supercritical source");negative+=2;
    if(p===9n)check(4n*n===d,"p=9 beta=1/4");
  }
  for(let j=0n;j<=90n;j++){
    // far exponent 3 alpha - 2/3 with alpha=j/90
    const n=9n*j-180n;
    check((n<=0n)===(j<=20n),"far scale");
    if(j>20n)negative++;else far++;
  }
  for(let a=1n;a<=8n;a++)for(let b=1n;b<=8n;b++)for(let s=1n;s<=8n;s++){
    // E=a^9, nu=b^9, z=s^36. Compare ninth powers to avoid roots.
    const E=a**9n, nu=b**9n,z=s**36n;
    // low coefficient^9 = E^3 * (U*z^(1/4))^16 / (U*z)^4;
    // U = nu^3/E; far coefficient^9 = E^12 / R^27 / L^6.
    const Un=nu**3n,Ud=E,ln=Un*z,ld=Ud;
    const mn=Un*s**9n,md=Ud,rn=E,rd=nu**2n*s**8n;
    const bn=nu**4n,bd=E;
    check(E**3n*mn**16n*ld**4n*bd**9n===md**16n*ln**4n*bn**9n,"source normalization");
    check(E**12n*rd**27n*ld**6n*bd**9n===rn**27n*ln**6n*bn**9n,"far normalization");
    normalized+=2;
  }
  return {band_fixtures:band,sharp_weight_fixtures:sharp,source_exponent_fixtures:source,far_exponent_admissible:far,normalization_fixtures:normalized,negative_exponent_controls:negative,scope:"exact arithmetic only; no PDE trajectory or theorem checker",native_CORE:"NOT_RUN",analytic_review:"PENDING",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(exactAudit(),null,2));
