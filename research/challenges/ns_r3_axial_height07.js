"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  const trim=p=>{while(p.length>1&&p[p.length-1]===0n)p.pop();return p};
  const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)));
  const scale=(a,k)=>trim(a.map(x=>x*BigInt(k)));
  const sub=(a,b)=>add(a,scale(b,-1));
  function mul(a,b){const p=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return trim(p)}
  const der=p=>trim(p.length>1?p.slice(1).map((v,i)=>BigInt(i+1)*v):[0n]);
  const shift=(p,n)=>trim(Array(n).fill(0n).concat(p));
  function unshift(p,n){assert(p.slice(0,n).every(x=>x===0n),"nonpolynomial divided power");return trim(p.slice(n).length?p.slice(n):[0n])}
  const eq=(p,q)=>p.length===q.length&&p.every((v,i)=>v===q[i]);
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function cutoff(k){const p=Array(2*k+1).fill(0n);for(let i=0;i<=k;i++)p[2*i]=(i%2?-1n:1n)*binom(k,i);return p}
  function evalAtReciprocal(p,d){d=BigInt(d);return p.reduce((s,x,i)=>s+x*d**BigInt(p.length-1-i),0n)}
  const sum=p=>p.reduce((s,x)=>s+x,0n);
  let profileChecks=0,modeChecks=0,cartChecks=0;
  for(let m=1;m<=8;m++)for(let k=4;k<=11;k++)for(let p=1;p<=3;p++){
    const c=cutoff(k), f=shift(c,m), h=shift(c,m+2*p);
    const wr=sub(mul(f,der(h)),mul(h,der(f)));
    assert(eq(wr,scale(shift(mul(c,c),2*m+2*p-1),2*p)),"Wronskian");
    const tau2=scale(unshift(wr,1),m);
    // Twice the reduced angular momentum source, from flux and from convection.
    const F2=scale(unshift(der(shift(tau2,2)),1),-1);
    const conv2=scale(add(sub(mul(f,der(der(h))),mul(h,der(der(f)))),unshift(wr,1)),-m);
    assert(eq(F2,conv2),"flux vs convection");
    const s=2*m+2*p-2;
    const closed2=scale(add(scale(shift(mul(c,c),s),2*m+2*p),scale(shift(mul(c,der(c)),s+1),2)),-2*m*p);
    assert(eq(F2,closed2),"explicit radial source");
    assert(sum(shift(tau2,2))===0n&&shift(tau2,2)[0]===0n,"zero integrated radial source");
    const d=4*(m+k+p);
    assert(evalAtReciprocal(F2,d)<0n&&evalAtReciprocal(scale(F2,-1),d)>0n,"opposite mean circulation recharge");
    profileChecks++;
  }
  let seed=0x9ca1b251;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
  const c=()=>BigInt(rand(41)-20),dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
  const arrayAdd=(a,b)=>a.map((x,i)=>x+b[i]), arrayNeg=a=>a.map(x=>-x);
  function angularD(a){const out=[];for(let k=0;k<a.length/2;k++){out.push(BigInt(k+1)*a[2*k+1],-BigInt(k+1)*a[2*k]);}return out}
  for(let n=0;n<2048;n++){
    const mode=()=>Array.from({length:16},c);
    const ur=mode(),ut=mode(),uz=mode(),rUt=mode(),zUt=mode(),zUz=mode();
    // rUr = r partial_r ur; rUr + ur + partial_theta ut + r partial_z uz = 0.
    const rUr=arrayNeg(arrayAdd(arrayAdd(ur,angularD(ut)),zUz));
    const Fc=-(dot(ur,rUt)+dot(uz,zUt)+dot(ut,angularD(ut))+dot(ur,ut));
    const Ff=-(2n*dot(ur,ut)+dot(rUr,ut)+dot(ur,rUt)+dot(zUz,ut)+dot(uz,zUt));
    assert(Fc===Ff,"arbitrary zero-mean solenoidal Fourier flux identity");
    assert(dot(ut,angularD(ut))===0n,"angular convection integrates to zero");
    modeChecks++;
    const x=[c(),c(),c()],u=[c(),c(),c()],G=Array.from({length:3},()=>[c(),c(),c()]);
    const gradL=[u[1]+x[0]*G[1][0]-x[1]*G[0][0],-u[0]+x[0]*G[1][1]-x[1]*G[0][1],x[0]*G[1][2]-x[1]*G[0][2]];
    assert(dot(u,gradL)===x[0]*dot(u,G[1])-x[1]*dot(u,G[0]),"Cartesian torque cancellation");
    cartChecks++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",radial_polynomial_profile_fixtures:profileChecks,angular_fourier_flux_fixtures:modeChecks,cartesian_torque_fixtures:cartChecks,total:profileChecks+modeChecks+cartChecks,scope:"exact polynomial and Fourier-symbol algebra; not an actual terminal NS evolution or formal continuum proof",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
