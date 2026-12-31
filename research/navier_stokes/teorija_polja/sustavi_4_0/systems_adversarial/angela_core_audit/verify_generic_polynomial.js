/* CORE p.9 generic symmetric traceless M verification.
 * Run: node verify_generic_polynomial.js
 * No dependencies; all coefficients are exact BigInt.
 * Variables [x1,x2,x3,a,b,c,d,e]; M=[[a,c,d],[c,b,e],[d,e,-a-b]].
 * Modulo s^k means exact polynomial division in x3, monic divisor s^k.
 *
 * The Hessian leading multiplier for P(w)=|w|^(2k)F_d(w) follows
 * analytically by Euler's formulas: 7 d(d-1)/15 +24 k d/15
 * +32 k(k-1)/15. This script checks the generic polynomial identities
 * on which that computation rests, rather than evaluating sample M.
 */
function verify() {
  const N=8;
  const key=a=>a.join(",");
  const zero=()=>new Map();
  const mon=(e,c=1n)=>c===0n?zero():new Map([[key(e),c]]);
  const variable=i=>{const e=Array(N).fill(0);e[i]=1;return mon(e)};
  const sum=(...ps)=>{
    const r=zero();
    for(const p of ps) for(const [k,c] of p){
      const q=(r.get(k)||0n)+c;
      if(q!==0n)r.set(k,q);else r.delete(k);
    }
    return r;
  };
  const scale=(p,c)=>c===0n?zero():new Map([...p].map(([k,v])=>[k,v*c]));
  const mul=(...ps)=>{
    let r=mon(Array(N).fill(0));
    for(const p of ps){
      const t=zero();
      for(const [a,c] of r)for(const[b,d]of p){
        const x=a.split(",").map(Number),y=b.split(",").map(Number);
        const k=key(x.map((v,i)=>v+y[i])),q=(t.get(k)||0n)+c*d;
        if(q!==0n)t.set(k,q);else t.delete(k);
      }
      r=t;
    }
    return r;
  };
  const pow=(p,k)=>mul(...Array(k).fill(p));
  const dot=(a,b)=>sum(...a.map((v,i)=>mul(v,b[i])));
  const diff=(p,i)=>{
    const r=zero();
    for(const[k,c]of p){
      const e=k.split(",").map(Number);
      if(e[i]){const n=e[i]--;r.set(key(e),c*BigInt(n));}
    }
    return r;
  };
  const remainder=(p,g)=>{
    let r=new Map(p);
    const deg=Math.max(...[...g.keys()].map(k=>+k.split(",")[2]));
    const leading=[...g].filter(([k])=>+k.split(",")[2]===deg);
    if(leading.length!==1||leading[0][1]!==1n)throw Error("Non-monic divisor");
    const le=leading[0][0].split(",").map(Number);
    if(le.some((n,i)=>i!==2&&n!==0))throw Error("Non-monic x3 divisor");
    for(;;){
      const avail=[...r].filter(([k])=>+k.split(",")[2]>=deg);
      if(!avail.length)break;
      const[k,c]=avail.sort((p,q)=>+q[0].split(",")[2]-+p[0].split(",")[2])[0];
      const e=k.split(",").map(Number).map((a,i)=>a-le[i]);
      r=sum(r,scale(mul(mon(e,c),g),-1n));
    }
    return r;
  };

  const x=[0,1,2].map(variable),[a,b,c,d,e]=[3,4,5,6,7].map(variable);
  const M=[[a,c,d],[c,b,e],[d,e,scale(sum(a,b),-1n)]];
  const v=M.map(row=>dot(row,x)),s=dot(x,x),z=dot(x,v);
  const h=v.map((vi,i)=>sum(scale(mul(s,vi),6n),scale(mul(z,x[i]),-15n)));
  const D=x.map((xi,i)=>x.map((xj,j)=>sum(
    scale(mul(z,xi,xj),105n),scale(mul(s,xi,v[j]),-30n),
    scale(mul(s,v[i],xj),-30n),i===j?scale(mul(s,z),-15n):zero(),
    scale(mul(s,s,M[i][j]),6n))));
  const derivativeRemainders=D.map((row,i)=>row.map((dij,j)=>
    sum(dij,scale(mul(s,diff(h[i],j)),-1n),scale(mul(h[i],x[j]),7n)).size));
  const Dh=D.map(row=>dot(row,h)),rho=dot(h,h),hDh=dot(h,Dh);
  const trD=sum(D[0][0],D[1][1],D[2][2]);
  const rhoDifference=sum(rho,scale(mul(pow(z,2),s),-45n),
    scale(mul(s,s,dot(v,v)),-36n));
  const dhRemainders=Dh.map((di,i)=>remainder(
    sum(di,scale(mul(pow(z,2),s,x[i]),270n)),pow(s,2)).size);
  const hDhRemainder=remainder(sum(hDh,scale(mul(pow(z,3),pow(s,2)),-1080n)),pow(s,3));
  const result={
    derivativeRemainders,
    trDterms:trD.size,
    rhoDifferenceTerms:rhoDifference.size,
    DhRemainderTerms:dhRemainders,
    hDhRemainderTerms:hDhRemainder.size,
    hDhTerms:hDh.size,
    centralProbeCount: [4,6,8].reduce((n,p)=>{
      for(let exponent3=0;exponent3<p;exponent3+=2)n+=p-exponent3+1;
      return n;
    },2)
  };
  if([...derivativeRemainders.flat(),result.trDterms,result.rhoDifferenceTerms,
      ...dhRemainders,result.hDhRemainderTerms].some(Boolean)||
      result.centralProbeCount!==49)throw Error(JSON.stringify(result));
  return result;
}
console.log(JSON.stringify(verify(),null,2));
