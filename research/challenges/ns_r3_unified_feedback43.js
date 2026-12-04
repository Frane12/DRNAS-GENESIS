function feedback43Selftest(){
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n);
  const add=(a,b)=>a.map((v,i)=>v+b[i]);
  const mul=(A,x)=>A.map(r=>dot(r,x));
  const scale=(a,k)=>a.map(v=>v*k);
  const sym=(a,b,c,d,e)=>[[a,b,c],[b,d,e],[c,e,-a-d]];
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const v=(i,k)=>[0,1,2].map(j=>BigInt((i*(j+3+k)+7*j+11*k)%23-11));
  let reaction=0,diffusion=0,clock=0,ledger=0,negative=0;
  for(let i=1;i<=256;i++){
    const w=v(i,1),a=v(i,2),b=v(i,3), c=v(i,4),d=v(i,5);
    const S=sym(...[...a,...b].slice(0,5)), H=sym(...[...c,...d].slice(0,5));
    const sw=mul(S,w), omega=[ [0n,-w[2],w[1]],[w[2],0n,-w[0]],[-w[1],w[0],0n] ];
    const lhs=2n*dot(sw,sw)-dot(w,mul(S,sw))-dot(w,mul(omega,mul(omega,w)))-dot(w,mul(H,w));
    assert(lhs===dot(sw,sw)-dot(w,mul(H,w)),"reaction");reaction++;
    const ws=[w,a,b], ss=[S,H,sym(...[...a,...d].slice(0,5))];
    let coef=0n;for(let j=0;j<=2;j++)for(let k=0;k<=2-j;k++){let l=2-j-k;coef+=dot(ws[j],mul(ss[k],ws[l]));}
    const pred=4n*dot(b,sw)+2n*dot(w,mul(ss[2],w))+2n*dot(a,mul(S,a))+4n*dot(a,mul(H,w));
    assert(2n*coef===pred,"diffusion product rule");diffusion++;
    const Z=BigInt(i+1),r=BigInt(i%7+1),F=BigInt(i%19-9),Fp=BigInt(i%17-8);
    const den=Z*(Z+r),denp=F*(2n*Z+r);
    assert(Fp*den-F*denp===Fp*Z*(Z+r)-F*F*(2n*Z+r),"clock derivative");clock++;
    const increments=[1n,BigInt(i%5+1),3n,2n], rates=v(i,6).concat([BigInt(i%13-6)]);
    let direct=0n,total=increments.reduce((x,y)=>x+y,0n), reconstructed=rates[0]*total;
    for(let j=0;j<4;j++){direct+=increments[j]*rates[j];if(j>0)reconstructed+=(rates[j]-rates[j-1])*increments.slice(j).reduce((x,y)=>x+y,0n);}
    assert(direct===reconstructed,"signed ledger");ledger++;
    if(i===1){const wrong=0n;assert(2n*coef!==wrong,"nonzero omitted diffusion control");negative++;}
  }
  return {reaction,diffusion,clock,ledger,negative,scope:"exact integer algebra only",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(feedback43Selftest()));
