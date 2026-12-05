function lock12Checks() {
  let seed=1209n; const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%17n-8n;};
  const field=()=>Array.from({length:5},()=>Array.from({length:3},()=>rand()));
  const plus=(a,b)=>a.map((v,i)=>v.map((x,j)=>x+b[i][j]));
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
  let split=0,budget=0,omitted=0;
  for(let n=0;n<512;n++){
    const v=field(),w=field(),u=plus(v,w),normal=field(),weights=Array.from({length:5},()=>1n+(rand()+8n));
    // Arbitrary linear tensor-to-scalar map. Not a discrete approximation of Riesz transforms.
    const C=Array.from({length:5},()=>Array.from({length:5},()=>Array.from({length:3},()=>Array.from({length:3},()=>rand()))));
    function T(a,b,c){
      let out=0n;
      for(let k=0;k<5;k++){
        let head=dot(a[k],b[k]);
        for(let l=0;l<5;l++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)
          head+=C[k][l][i][j]*(a[l][i]*b[l][j]+b[l][i]*a[l][j]);
        out-=weights[k]*head*dot(c[k],normal[k]);
      }
      return out;
    }
    const diff=T(u,u,u)-T(v,v,v);
    const ab=T(w,u,u)+T(v,w,u), last=T(v,v,w);
    assert(diff===ab+last,"full cubic telescope");split++;
    if(last!==0n){assert(diff!==ab,"omitted last-slot coupling");omitted++;}
    const m=BigInt(n+1); let integral=0n;
    for(let j=m;j>0n;j--){
      // H decreases linearly from j^2 to (j-1)^2 on a segment.
      // Integral H^(-1/2)(-dH) = 2*(j-(j-1)).
      const dH=j*j-(j-1n)*(j-1n);
      assert(dH<=2n*j,"lower endpoint quadrature bound");
      if(j>1n)assert(dH>=2n*(j-1n),"upper endpoint quadrature bound");
      integral+=2n;
    }
    assert(integral===2n*m,"exact adaptive tail budget");budget++;
  }
  assert(omitted>0,"negative controls not vacuous");
  return {cubic_telescopes:split,nonzero_omitted_slot_controls:omitted,adaptive_tail_budget_fixtures:budget,scope:"finite algebra and exact scalar integrals; not pressure estimates or NS trajectories",native_CORE:"NOT_RUN",global_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock12Checks(),null,2));
