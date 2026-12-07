"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
  function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const d=gcd(a,b);return[a/d,b/d]}
  const mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]), add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), div=(a,b)=>q(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
  function pow(a,n){if(n<0)return pow(q(a[1],a[0]),-n);return q(a[0]**BigInt(n),a[1]**BigInt(n))}
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function poly(m,step){const p=Array(m*step+1).fill(0n);for(let i=0;i<=m;i++)p[step*i]=(i%2?-1n:1n)*binom(m,i);return p}
  const der=p=>p.slice(1).map((v,i)=>BigInt(i+1)*v);
  function momentSquare(p,j,symmetric){let out=q(0);for(let i=0;i<p.length;i++)for(let k=0;k<p.length;k++){const m=i+k+j;if(symmetric&&m%2)continue;out=add(out,q((symmetric?2n:1n)*p[i]*p[k],m+1));}return out}
  let profiles=0,scales=0; const examples=[];
  for(const m of [4,5,8,12])for(const n of [4,6,9,13]){
    const f=poly(m,1),g=poly(n,2),fr=der(f),gz=der(g),gzz=der(gz);
    const R=momentSquare(f,1,false),P=mul(q(4),momentSquare(fr,2,false));
    const direct=add(momentSquare(f,0,false),momentSquare(f.map((v,i)=>BigInt(1+2*i)*v),0,false));
    assert(eq(P,direct),"radial gradient identity");
    const L=momentSquare(g,0,true),Lz=momentSquare(gz,0,true),Lzz=momentSquare(gzz,0,true);
    const e=mul(q(1,2),mul(R,L)),gp=mul(P,L),g1=mul(R,Lz),gpz=mul(P,Lz),g2=mul(R,Lzz);
    assert([e,gp,g1,gpz,g2].every(x=>x[0]>0n),"positive moments");
    profiles++;
    for(const k of [2,3,4,8,16,32,64,128]){
      const a=q(1,k*k),H=q(1,k),ratio=sq(div(a,H));
      const Y=add(mul(gp,mul(H,pow(a,-2))),div(g1,H));
      const Dz=add(div(gpz,mul(sq(a),H)),mul(g2,pow(H,-3)));
      const scaled=mul(pow(a,4),mul(Y,Dz));
      const factored=mul(add(gp,mul(g1,ratio)),add(gpz,mul(g2,ratio)));
      assert(eq(scaled,factored),"anisotropic axial product");
      assert(le(mul(gp,gpz),scaled)&&le(scaled,mul(add(gp,g1),add(gpz,g2))),"uniform logarithmic-cost bounds");
      const ellSquared=div(Y,Dz),normalized=div(ellSquared,sq(H));
      assert(eq(normalized,div(add(gp,mul(g1,ratio)),add(gpz,mul(g2,ratio)))),"actual axial length scaling");
      assert(le(div(gp,add(gpz,g2)),normalized)&&le(normalized,div(add(gp,g1),gpz)),"axial length bounds");
      const speed=div(mul(q(2),add(gp,mul(g1,ratio))),e);
      const Hdot=div(mul(q(-1),speed),mul(q(2),mul(a,H)));
      assert(eq(mul(e,Hdot),mul(q(-1),Y)),"energy equality clock");
      assert(le(div(mul(q(2),gp),e),speed)&&le(speed,div(mul(q(2),add(gp,g1)),e)),"two-sided clock bounds");
      assert(le(mul(q(k),gp),mul(a,Y)),"super-type-I enstrophy");
      scales++;
      if(m===4&&n===4)examples.push({k,a:a.join("/"),H:H.join("/"),aY_over_pi:mul(a,Y).join("/"),a4_YDz_over_pi2:scaled.join("/")});
    }
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",profile_pairs:profiles,anisotropic_scale_fixtures:scales,examples,scope:"exact polynomial moments and anisotropic energy-law countercontrol; not an actual NS solution or a formal continuum proof",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
