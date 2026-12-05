function lock24Checks(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let r=a%b;a=b;b=r}return a};
 const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),div=(a,[c,d])=>mul(a,f(d,c)),pow=([a,b],n)=>n<0?f(b**BigInt(-n),a**BigInt(-n)):f(a**BigInt(n),b**BigInt(n));
 const eq=([a,b],[c,d])=>a*d===b*c,le=([a,b],[c,d])=>a*d<=b*c,gt=(a,b)=>!le(a,b);
 const str=([a,b])=>`${a}/${b}`,z=f(0n),one=f(1n);
 const choose=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
 const poly=(k)=>Array.from({length:2*k+1},(_,i)=>i%2?z:f((i/2%2?-1n:1n)*choose(k,i/2)));
 const pAdd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]??z,b[i]??z));
 const pMul=(a,b)=>{let out=Array.from({length:a.length+b.length-1},()=>z);a.forEach((v,i)=>b.forEach((w,j)=>{out[i+j]=add(out[i+j],mul(v,w))}));return out};
 const pScale=(a,c)=>a.map(v=>mul(v,c));
 const pShift=(a,k)=>Array.from({length:k},()=>z).concat(a);
 const pDer=a=>a.slice(1).map((v,i)=>mul(v,f(BigInt(i+1))));
 const pInt=a=>[z,...a.map((v,i)=>div(v,f(BigInt(i+1))))];
 const integ=a=>pInt(a).reduce(add,z);
 const mprod=(...xs)=>xs.reduce(pMul,[one]);
 let seed=2407n;
 const rand=()=>{seed=(48271n*seed)%2147483647n;return seed%31n-15n};
 let chain=0,divs=0,layers=0,ledger=0;
 for(let i=0;i<512;i++){
  const m=BigInt(i%17+1), L=f(BigInt(i%33+1),2n);
  const N=[[rand(),rand(),rand()],[rand(),rand(),rand()],[0n,0n,0n]];
  const tr=N[0][0]+N[1][1],d=[rand(),rand(),-m*tr], n2=N.flat().reduce((s,x)=>s+x*x,0n),d2=d.reduce((s,x)=>s+x*x,0n);
  const du=N.map((row,k)=>row.map((v,j)=>m*v+(k===2?d[j]:0n)));
  ok(du[0][0]+du[1][1]+du[2][2]===0n,"solenoidal jet");
  const h=gt(f(m),L)?sub(f(m),L):z;
  const dj=N.map((row,k)=>row.map((v,j)=>add(mul(h,f(v)),k===2&&gt(f(m),L)?f(d[j]):z)));
  const pairing=du.flat().reduce((s,v,j)=>add(s,mul(f(v),dj.flat()[j])),z);
  ok(eq(pairing,gt(f(m),L)?add(f(d2),mul(h,f(m*n2))):z),"truncated viscous pairing");chain++;
  const djdiv=add(add(dj[0][0],dj[1][1]),dj[2][2]);
  ok(eq(mul(f(m),djdiv),gt(f(m),L)?mul(L,f(d[2])):z),"truncated divergence");divs++;
  const X=[f(m*m,2n),f(-m),f(1n,2n)],D=[f(d2+m*m*n2),f(-m*n2)],P=[z,f(d[2],m)];
  const moment=a=>a.reduce((s,v,k)=>add(s,mul(v,f(m**BigInt(k+1),BigInt(k+1)))),z);
  ok(eq(moment(X),f(m**3n,6n)),"energy layer");
  ok(eq(moment(D),f(2n*m*d2+m**3n*n2,2n)),"dissipation layer");
  ok(eq(moment(P),f(m*d[2],2n)),"pressure layer");
  const mt=rand(),Lt=rand();
  const epscoef=mul(h,f(mt-Lt));
  if(gt(h,z))ok(eq(epscoef,sub(mul(h,f(mt)),mul(h,f(Lt)))),"moving threshold");
  layers++;
  const q=f(BigInt(i+1),513n),l=f(BigInt(i%7+1),3n),a=mul(l,pow(q,2));
  const G=div(one,mul(f(4n),pow(q,3)));
  if(le(a,one)){
    const dqdt=neg(G);
    const Xq=mul(q,pow(sub(one,a),2));
    const direct=mul(dqdt,sub(pow(sub(one,a),2),mul(f(4n),mul(a,sub(one,a)))));
    const pressure=mul(G,sub(mul(f(6n),a),mul(f(5n),pow(a,2))));
    ok(eq(direct,sub(pressure,G))&&le(z,pressure)&&le(z,Xq),"scalar level balance");
  }
  const qcross=f(1n,BigInt(i+2)),lambda=pow(qcross,-2);
  const integratedP=sub(mul(f(2n),mul(lambda,pow(qcross,3))),mul(pow(lambda,2),pow(qcross,5)));
  ok(eq(integratedP,qcross),"exact integrated level charge");
  ok(eq(mul(lambda,integratedP),pow(qcross,-1)),"normalized charge");
  const intD=mul(G,pow(q,-2)),intP=mul(intD,f(4n,3n));
  ok(eq(sub(intP,intD),div(one,mul(f(12n),pow(q,5)))),"scalar cubic layer balance");
  ledger++;
 }
 const angular=a=>a.reduce((s,v,i)=>i%2?s:add(s,mul(v,f(choose(i,i/2),BigInt(i/2+1)*2n*4n**BigInt(i/2)))),z);
 const p2=[f(-1n),z,f(3n)],sin2=[one,z,f(-1n)],csin=[z,z,one,z,f(-1n)];
 ok(eq(angular(pMul(p2,sin2)),f(-3n,16n)),"angular A term");
 ok(eq(angular(pAdd(pMul(p2,p2),pScale(csin,f(-6n)))),f(-1n,16n)),"angular B term");
 ok(eq(angular(pScale(csin,f(-2n))),f(-1n,8n)),"angular derivative B term");
 const rows=[];
 for(let k=4;k<=9;k++){
  const F=poly(k),Fp=pDer(F),Fpp=pDer(Fp),F2=pMul(F,F),F4=pMul(F2,F2);
  const radial=pAdd(F,pShift(Fp,1));
  const W=mul(f(3n,4n),integ(pShift(mprod(F,F,F),5)));
  const D=mul(f(3n,2n),integ(pShift(mprod(F,pAdd(pMul(radial,radial),F2)),3)));
  const NS=mul(f(3n,4n),add(integ(pShift(mprod(F2,Fpp),5)),mul(f(4n),integ(pShift(mprod(F2,Fp),4)))));
  ok(gt(D,z)&&eq(NS,neg(D)),"independent swirl NS cubic derivative");
  const J=pInt(pShift(F2,4)),A=integ(pShift(F4,5)),B=integ(pMul(pDer(pShift(F2,1)),J));
  ok(eq(B,neg(A)),"independent pressure integration by parts");
  const variation=mul(f(1n,8n),add(mul(f(3n),A),B));
  ok(eq(variation,mul(f(1n,4n),A))&&gt(variation,z),"positive pressure first variation");
  rows.push({k,cubic_over_pi_squared:str(W),cubic_dissipation_over_pi_squared:str(D),pressure_first_variation_over_pi_squared:str(variation),integrated_level_first_variation_over_pi_squared:str(mul(f(1n,2n),variation))});
 }
 return {truncated_viscous_jet_cases:chain,divergence_jet_cases:divs,layer_moment_cases:layers,scalar_ledger_cases:ledger,angular_moments:3,radial_profiles:rows,scope:"exact finite local jets, polynomial initial-state moments and abstract speed ledger; not a PDE trajectory or theorem checker",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(lock24Checks(),null,2));
