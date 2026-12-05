function audit(){
  const S=10n**40n,N=2n**28n;
  const check=(v,m)=>{if(!v)throw Error(m)};
  const ceil=(a,b)=>(a+b-1n)/b;
  function expBounds(n,d){
    check(d>0n&&n>=0n&&n<=16n*d,"exp range");
    let l=S,h=S,L=S,H=S;
    for(let k=1n;k<=96n;k++){
      l=l*n/(d*k);h=ceil(h*n,d*k);
      L+=l;H+=h;
    }
    const tail=2n*ceil(h*n,d*97n);
    return [L,H+tail];
  }
  function verdict(qn,qd,jn,jd){
    if(qd<=0n||jd<=0n||qn<0n||qn>=qd||jn<0n)return "OUT_OF_DOMAIN";
    const [l,h]=expBounds((qd-qn)*jd+jn*qd,qd*jd);
    if(qn*h<qd*S)return "PASS";
    if(qn*l>=qd*S)return "FAIL";
    return "UNKNOWN_ROUNDING";
  }
  function brackets(jn,jd){
    let lo=0n,hi=N;
    while(hi-lo>1n){
      const m=(lo+hi)/2n,v=verdict(m,N,jn,jd);
      check(v==="PASS"||v==="FAIL","root rounding");
      if(v==="PASS")lo=m;else hi=m;
    }
    check(verdict(lo,N,jn,jd)==="PASS","lower strict");
    check(verdict(hi,N,jn,jd)!=="PASS","upper nonadmitted");
    let a=0n,b=N;
    while(b-a>1n){
      const c=(a+b)/2n;
      if(jd*(N-c)**2n>=jn*c*N)a=c;else b=c;
    }
    check(jd*(N-a)**2n>=jn*a*N&&jd*(N-b)**2n<=jn*b*N,"optimum cap bracket");
    const [el,eh]=expBounds(jn*N,jd*(N-a));
    // c*exp(-j/(1-c)) <= b/N * exp(-j/(1-a/N)).
    const fixedLo=a*S/eh, fixedHi=ceil(b*S,el);
    check(lo>fixedHi,"strict improvement");
    return {j:`${jn}/${jd}`,denominator:String(N),new_lower:String(lo),new_upper:String(hi),fixed_lower:String(fixedLo),fixed_upper:String(fixedHi),gain_lower_percent:Number((lo-fixedHi)*10000n/fixedHi)/100};
  }
  const rows=[[1n,16n],[1n,4n],[1n,2n],[1n,1n],[2n,1n],[4n,1n],[33n,4n]].map(([n,d])=>brackets(n,d));
  let young=0,monotone=0;
  for(let p=1n;p<=4n;p++)for(let q=1n;q<=4n;q++)for(let v=0n;v<4n;v++)for(let a=1n;a<=4n;a++){
    check(4n*a*(a*q*q-v*p*q)+v*v*p*p===(2n*a*q-v*p)**2n,"Young square");young++;
    const X=p*p,B=q,twonu=X+B+a;
    check(X*(twonu-X-B)<=(X+B)*(twonu-X),"residual reserve monotonicity");monotone++;
  }
  const G=2n**24n,D=G*G;
  check(32n*(D+1n)**2n<33n*D*D,"packet J<33");
  check(50000n*32n*(D+1n)*(7n*D+4n)<G*D*D,"packet F<1/50000");
  check(verdict(3n,50000n,33n,4n)==="PASS","packet radius");
  check(20000n*BigInt(rows[6].fixed_upper)<N,"packet fixed cap cannot admit epsilon even with F=0 at same J bound");
  const controls=[
    [verdict(1n,1n,0n,1n),"OUT_OF_DOMAIN"],
    [verdict(2n,1n,0n,1n),"OUT_OF_DOMAIN"],
    [verdict(-1n,10n,1n,1n),"OUT_OF_DOMAIN"],
    [verdict(1n,10n,-1n,1n),"OUT_OF_DOMAIN"],
    [verdict(3n,10n,1n,1n),"FAIL"],
    [verdict(1n,10n,1n,1n),"PASS"],
    [verdict(0n,1n,33n,4n),"PASS"],
    [verdict(999n,1000n,0n,1n),"PASS"]
  ];
  for(const [a,b] of controls)check(a===b,"negative/boundary control");
  return {scope:"ARITHMETIC_ONLY_R3_CONDITIONAL",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN",young,monotone,controls:controls.length,rows,packet:{nu:"1",M:"8",gamma:"1/16777216",J_upper:"33",F_upper:"1/50000",epsilon:"1/10000",z:"3/50000",initial_Xminus1_lower:"8/3-1/10000>2"}};
}
console.log(JSON.stringify(audit(), null, 2));
