"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  const sum=a=>a.reduce((s,v)=>s+v,0n);
  const sq=a=>a*a;
  const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  let seed=0x5ca10e23;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
  const coeff=()=>BigInt(rand(41)-20);
  let sources=0,fourier=0,production=0,scaling=0;
  for(let n=0;n<4096;n++){
    const G=Array.from({length:3},()=>Array.from({length:3},coeff));
    G[2][2]=-G[0][0]-G[1][1];
    const w=G.map(row=>row[2]);
    const omega=[G[2][1]-G[1][2],G[0][2]-G[2][0],G[1][0]-G[0][1]];
    assert(dot(omega,G[2])===omega[2]*w[2]+w[0]*G[2][1]-w[1]*G[2][0],"axial vorticity source");
    sources++;
    let t=0n,h=0n;
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
      t+=G[i][k]*G[j][i]*G[j][k];
      h+=i===2&&j===2?-(G[0][0]+G[1][1])*sq(G[2][k]):G[i][k]*G[j][i]*G[j][k];
    }
    const X=sum(G.slice(0,2).flat().map(sq)), Y=sum(G.flat().map(sq));
    assert(t===h&&sq(t)<=900n*X*sq(Y),"horizontal component cubic identity and bound");
    production++;
    const k=Array.from({length:3},coeff),u=cross(k,Array.from({length:3},coeff));
    assert(dot(k,u)===0n,"solenoidal Fourier mode");
    const a=dot(k,k)*(sq(u[0])+sq(u[1]));
    const b=sq(cross(k,u)[2])+sq(k[2])*dot(u,u);
    assert(a===b,"horizontal-gradient axial-vorticity div-curl identity");
    fourier++;
    // Use normalized length H=1 and a=1/m^3; exact cubes avoid fractional norms.
    // Generic positive rational rescaled profile moments.
    const m=BigInt(2+rand(100)),E0=BigInt(1+rand(100)),L3cube=BigInt(1+rand(100)),
      Gh=BigInt(1+rand(100)),Gz=BigInt(rand(101));
    const actualX=m**6n*Gh+Gz;
    const W3square=m*m; // ||w||_3^2 = m^2 * L3cube^(2/3)
    const numerator=E0**3n*W3square**3n*L3cube**2n,denominator=actualX**3n;
    // R^3 <= (E0^3 * L3cube^2/Gh^3)*(a/H)^4.
    assert(numerator*Gh**3n*m**12n<=denominator*E0**3n*L3cube**2n,"aspect-ratio energy gate");
    scaling++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",axial_source_fixtures:sources,horizontal_production_fixtures:production,solenoidal_fourier_fixtures:fourier,anisotropic_gate_fixtures:scaling,total:sources+production+fourier+scaling,scope:"integer matrix and Fourier-symbol identities and exact rescaling; not a solution of NS or formal continuum proof",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
