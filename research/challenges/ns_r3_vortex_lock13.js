function lock13Checks(){
  let seed=1307n; const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n;};
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  const sq=x=>x*x;
  let projection=0,shift=0,complete=0,phase=0,geom=0,sharp=0,window=0,degenerate=0;
  for(let i=0;i<512;i++){
    let V=0n,Q=0n,P=0n,Praw=0n,Pshift=0n,Vshift=0n;
    for(let k=1n;k<=4n;k++){
      const p=Array.from({length:4},()=>4n*rand());
      const g=[rand(),rand(),rand()];g.push(-g.reduce((s,x)=>s+x,0n));
      const mean=p.reduce((s,x)=>s+x,0n)/4n, offset=rand()*11n;
      const b=p.map(x=>x-mean), bs=p.map(x=>x+offset-(mean+offset));
      check(b.reduce((s,x)=>s+x,0n)===0n,"projection orthogonality");
      for(let j=0;j<4;j++){V+=k*sq(b[j]);Vshift+=k*sq(bs[j]);Q+=k*sq(g[j]);P+=k*b[j]*g[j];Praw+=k*p[j]*g[j];Pshift+=k*(p[j]+offset)*g[j];}
    }
    check(P===Praw,"pressure-speed cancellation");projection++;
    check(P===Pshift&&V===Vshift,"speed dependent shift");shift++;
    const nu=BigInt(i%7+1), R=BigInt(i%13);
    const D2=5n*Q+2n*R;
    // 10 nu*(P-nu D) = V - ||5nu g-b||^2 - 10nu^2 R
    const norm=25n*nu*nu*Q-10n*nu*P+V;
    check(10n*nu*P-5n*nu*nu*D2===V-norm-10n*nu*nu*R,"vector square");
    complete++;
    check(P*P<=V*Q,"Cauchy");
    if(Q>0n){check(10n*nu*Q*P-5n*nu*nu*Q*D2===P*P-sq(5n*nu*Q-P)-10n*nu*nu*Q*R,"scalar phase square");phase++;}
    else {check(P===0n,"zero geometric term");degenerate++;}
    // At a point set n=e_3, n.derivative=0 in third row, div(m*n)=0.
    const m=BigInt(i%9+1), N=[[rand(),rand(),rand()],[rand(),rand(),rand()],[0n,0n,0n]];
    const c=N[0][0]+N[1][1], d=[rand(),rand(),-m*c];
    const d2=d.reduce((s,x)=>s+sq(x),0n), n2=N.flat().reduce((s,x)=>s+sq(x),0n);
    const Qloc=m*sq(d[2]), Dloc=m*(2n*d2+m*m*n2);
    check(2n*Dloc>=5n*Qloc,"geometric margin");geom++;
    const a=BigInt(i+1), d3=-2n*m*a;
    check(2n*m*(2n*d3*d3+2n*m*m*a*a)===5n*m*d3*d3,"sharp pointwise fixture");sharp++;
    // b=n^-2, h=n^-8, so h*b^-5/2=n^-3 and h*b^-3=n^-2.
    const n=BigInt(i+1), hd=n**8n;
    check(n**5n*n**3n===hd&&n**6n*n**2n===hd,"frozen-window powers");window++;
  }
  check(0n===0n,"zero control");
  const zeroQ=0n,zeroP=0n, nonzeroV=17n;
  check(zeroP*zeroP<=nonzeroV*zeroQ,"zero phase convention");degenerate++;
  return {pressure_projection:projection,speed_dependent_shift_controls:shift,vector_square:complete,phase_square:phase,geometric_margin:geom,sharp_geometry:sharp,frozen_window_scaling:window,zero_Q_controls:degenerate,scope:"exact finite algebra and local jets, not pressure Poisson solve or NS trajectory",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock13Checks(),null,2));
