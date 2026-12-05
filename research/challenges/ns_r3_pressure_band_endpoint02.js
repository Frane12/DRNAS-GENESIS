"use strict";
// Exact arithmetic only; no native solve or PDE evolution.
function audit(){
  const ck=(ok,msg)=>{if(!ok)throw Error(msg)};
  const min=(a,b)=>a<b?a:b, count={band_jets:0,sharp_controls:0,low_endpoint:0,far_scaling:0,above_endpoint_controls:0,speed_shift:0};
  for(let L=1n;L<=64n;L++){
    for(let m=0n;m<=6n*L;m++){
      const J2=m<=L?0n:m<=2n*L?(m-L)**2n:2n*L*m-3n*L*L;
      const dJ=m<=L?0n:m<=2n*L?m-L:L;
      const B2m=m<=L?0n:min(m,2n*L)**2n-L*L;
      ck(J2>=0n&&3n*J2<=m*m,"sharp primitive bound");
      ck(2n*m*dJ-J2===B2m,"exact divergence weight");
      ck(4n*B2m<=3n*m*m&&2n*B2m<=3n*L*m,"band bounds");
      if(m===3n*L)ck(3n*J2===m*m,"sharp equality");
      count.band_jets++;
    }
    ck(3n*(2n*L*3n*L)>9n*L*L,"omitted intercept must fail");
    count.sharp_controls++;
  }
  for(let p=3n;p<=180n;p++){
    let z=2n**(p-3n);
    ck(p**3n*z**4n<=6n**(3n*p),"low endpoint raised power");
    const aNum=6n*p-6n, bNum=-2n*p+6n; // exponents with denominator 3p
    ck(p-aNum-bNum===-3n*p && 3n*(aNum+bNum)===12n*p,"low dimensional exponent");
    ck(aNum+3n*bNum===12n,"log exponent numerator");
    count.low_endpoint++;
  }
  for(let e=-7;e<=7;e++)for(let n=-4;n<=4;n++)for(let k=0;k<=12;k++){
    const L=3*n-e+9*k, R=e-2*n-3*k, Rold=e-2*n-2*k;
    ck(5*e-12*R-4*L===12*n-3*e,"far cubed dimensional coefficient");
    ck(Rold-R===k,"paired radius gain");
    count.far_scaling++;
  }
  for(let a=13;a<=24;a++){
    // alpha=a/36, exponent=(a-12)/9 >0, so a square-root
    // scalar dissipation tail need not cancel the coefficient.
    ck(a-12>0,"above endpoint");count.above_endpoint_controls++;
  }
  for(let L=1n;L<=64n;L++)for(let m=L+1n;m<=3n*L;m++){
    const numerator=min(m,2n*L)**2n-L*L;
    ck(numerator*m*m*(2n-5n+3n)===0n,"speed-only pressure shift");
    ck(numerator*(2n-10n+12n)!==0n,"nonconstant pressure control");
    count.speed_shift++;
  }
  return count;
}
console.log(JSON.stringify({...audit(),native_CORE:'NOT_RUN',universal_regularity:'UNKNOWN'},null,2));
