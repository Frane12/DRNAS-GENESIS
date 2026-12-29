// Closed-form periodic regression, no FFT and no supplied source cancellation.
// Node.js or compatible JavaScript engine. Float64 diagnostics only.

const NU=.11,B=.03,C1=.045,C2=.035,END=.45,H=Math.PI/2;
function gauss(n){const nodes=[];for(let i=1;i<=n;i++){let x=Math.cos(Math.PI*(i-.25)/(n+.5));let d;for(let j=0;j<30;j++){let p=1,q=x;for(let k=2;k<=n;k++){let v=((2*k-1)*x*q-(k-1)*p)/k;p=q;q=v;}d=n*(p-x*q)/(1-x*x);const delta=q/d;x-=delta;if(Math.abs(delta)<1e-15)break;}nodes.push([x,2/((1-x*x)*d*d)]);}return nodes;}
function replay(n,nt){
 const nodes=gauss(n),times=gauss(nt);
 function tail(Z,f){
  const k=2*f/Z, a=[0,0,0,0,0,0,0];
  if(k>=Math.SQRT2)return a;
  const l=Math.asin(Math.sqrt(Math.max(k*k-1,0))),j=Math.asin(Math.min(k,1)),v=Math.sqrt(Z);
  for(const [lo,hi] of [[l,j],[j,H]])if(hi>lo)for(const [x0,wx0] of nodes){
   const z=(x0+1)/2,x=lo+(hi-lo)*(1-Math.cos(Math.PI*z))/2,wx=wx0*(hi-lo)*Math.PI*Math.sin(Math.PI*z)/4,sx=Math.sin(x),cx=Math.cos(x);
   const start=Math.asin(Math.sqrt(Math.max(0,Math.min(1,k*k-sx*sx))));
   for(const [y0,wy0] of nodes){
    const y=(start+H)/2+(H-start)*y0/2,wy=wy0*(H-start)/2,sy=Math.sin(y),cy=Math.cos(y),R=Math.hypot(sx,sy),g=Z*R/2;
    const rad=((sx*cx)**2+(sy*cy)**2)/R**2, turn=((sy*cx)**2+(sx*cy)**2)/R**2;
    const e=Math.log1p((g-f)/(f+B)), N=NU*Z*turn/(R/2),w=wx*wy*4/Math.PI**2;
    a[0]+=w*(g-f);a[1]+=w*((g+B)*e-(g-f));a[2]+=w*NU*Z*Z*rad/(g+B);a[3]+=w*N*e;
    // 64 branches of the periodic cell; evaluate the original tensor at each.
    let qp=0,qv=0,qs=0;
    for(let i=0;i<8;i++)for(let j=0;j<8;j++){
      const X=(i%2===0?1:-1)*x/2+Math.floor(i/2)*Math.PI/2;
      const Y=(j%2===0?1:-1)*y/2+Math.floor(j/2)*Math.PI/2;
      const ux=v*Math.sin(X)*Math.cos(Y),uy=-v*Math.cos(X)*Math.sin(Y);
      const m=v*Math.cos(X)*Math.cos(Y),k0=v*Math.sin(X)*Math.sin(Y);
      const gx=Z*Math.sin(2*X)/2,gy=Z*Math.sin(2*Y)/2;
      const ex=gx/g,ey=gy/g,dx=Z*Math.cos(2*X),dy=Z*Math.cos(2*Y);
      const rx=ex*dx,ry=ey*dy;
      const bxx=ex*rx/(g+B)+e/g*(dx-ex*rx), byx=ey*rx/(g+B)-e/g*ey*rx;
      const bxy=ex*ry/(g+B)-e/g*ex*ry, byy=ey*ry/(g+B)+e/g*(dy-ey*ry);
      qp+=-gx*ux*bxx-gx*uy*bxy-gy*ux*byx-gy*uy*byy;
      const vv=2*NU*(m*m+k0*k0), off=4*NU*m*k0;
      qv+=vv*(bxx+byy)+off*(bxy+byx);
      qs+=e*(ux*rx+uy*ry);
    }
    a[4]+=w*qp/64;a[5]+=w*qv/64;a[6]+=w*qs/64;
   }
  }
  return a;
 }
 function rates(t){
  const Z=Math.exp(-4*NU*t),p=C2*(1+Z)**1.25/Z**.25,F=C1*(1+Z)+p,Fp=-4*NU*Z*(C1+1.25*p/(1+Z))+NU*p,bar=2*C1+C2*2**1.25/Z**.25,bp=NU*(bar-2*C1);
  const [S,E,Dr,Da,qp,qv,qSigma]=tail(Z,F),[Sb,Eb,Drb,Dab,qpb,qvb,qSigmab]=tail(Z,bar);
  // No replacement of either signed source by zero.
  return [qp+qv-Fp*S/(B+F)-.75*Da, qSigmab+Dr-Drb+.25*Da-Dab-bp*Sb/(B+bar), E-Eb,qp,qv,qSigma,qSigmab];
 }
 const I=[0,0,0,0,0,0,0];
 for(const [t,w] of times){const r=rates(END/2*(1+t));for(let i=0;i<I.length;i++)I[i]+=END/2*w*r[i];}
 const gap=rates(END)[2]-rates(0)[2];
 return {n,nt,direct:I[0],bulk:I[1],gap,reconstructed:I[1]+gap,signedDefect:I[0]-I[1]-gap,integratedPressure:I[3],integratedMixedViscosity:I[4],integratedSigmaF:I[5],integratedSigmaBar:I[6]};
}

for(const [n,nt] of [[12,24],[24,24],[32,32]])console.log(JSON.stringify(replay(n,nt)));
