"use strict";
function audit(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
  function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
  const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  function binom(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
  function moment(j,m){let s=q(0);for(let k=0;k<=m;k++)s=add(s,q((k%2?-1n:1n)*binom(m,k),BigInt(j+2*k+1)));return s}
  const profiles=[];
  for(let m=4;m<=14;m++){
    const E=mul(q(4,3),moment(4,2*m));
    const G=mul(q(32*m*m,3),moment(6,2*m-2));
    // Independent integration by parts: f''+4/r f' = -10m(1-r^2)^(m-1)+4m(m-1)r^2(1-r^2)^(m-2).
    const G2=mul(q(8,3),add(mul(q(10*m),moment(4,2*m-1)),mul(q(-4*m*(m-1)),moment(6,2*m-2))));
    assert(eq(G,G2),"gradient/Laplacian moments mismatch");
    const k2=q(2n*G[0]*E[1],G[1]*E[0]);
    assert(eq(mul(E,k2),mul(q(2),G)),"global energy clock mismatch");
    assert(k2[0]>k2[1]&&E[0]>0n,"positive concentration coefficient");
    profiles.push({m,E_over_pi:E.join("/"),G_over_pi:G.join("/"),k_squared:k2.join("/")});
  }
  let state=0x65c11a27;function rand(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n}
  function unionLength(intervals){const a=intervals.map(x=>[...x]).sort((x,y)=>x[0]-y[0]);let out=0,l=0,h=0,first=true;for(const [x,y] of a){if(first){[l,h]=[x,y];first=false}else if(x<=h){h=Math.max(h,y)}else{out+=h-l;[l,h]=[x,y]}}return first?0:out+h-l}
  let thresholdChecks=0, coveringChecks=0;
  for(let k=0;k<1024;k++){
    const r=1+rand(20), atoms=Array.from({length:1+rand(40)},()=>({z:rand(301)-150,w:1+rand(20),h:rand(r+1)}));
    const total=atoms.reduce((s,a)=>s+a.w,0);
    const ends=[...new Set(atoms.flatMap(a=>[a.z-a.h,a.z+a.h]))].sort((a,b)=>a-b);
    let massIntegral=0,highLength=0;
    for(let i=1;i<ends.length;i++){
      const l=ends[i-1],h=ends[i],sum=atoms.filter(a=>2*(a.z-a.h)<l+h&&l+h<2*(a.z+a.h)).reduce((s,a)=>s+a.w,0);
      massIntegral+=(h-l)*sum;
      if(3*sum>=r)highLength+=h-l; // normalized illustrative epsilon=1/3, nu=1
    }
    assert(massIntegral===atoms.reduce((s,a)=>s+2*a.h*a.w,0),"axial marginal identity");
    assert(massIntegral<=2*r*total&&highLength*r<=3*massIntegral,"Fubini/Markov bound");
    thresholdChecks++;
    const candidates=Array.from({length:40},()=>({z:rand(361)-180,r:1+rand(40)})).filter(c=>3*atoms.filter(a=>Math.abs(a.z-c.z)<=c.r).reduce((s,a)=>s+a.w,0)>=c.r);
    const selected=[];
    for(const c of candidates.sort((a,b)=>b.r-a.r)){
      if(selected.every(s=>Math.abs(c.z-s.z)>c.r+s.r))selected.push(c);
    }
    assert(candidates.every(c=>selected.some(s=>Math.abs(c.z-s.z)+c.r<=3*s.r)),"finite 3-cover");
    const sumR=selected.reduce((s,c)=>s+c.r,0);
    assert(sumR<=3*total,"disjoint mass budget");
    assert(unionLength(candidates.map(c=>[c.z-c.r,c.z+c.r]))<=6*sumR,"cover length");
    coveringChecks++;
  }
  return {status:"PASS_EXACT_ALGEBRA_ONLY",profile_fixtures:profiles,axial_marginal_fixtures:thresholdChecks,finite_covering_fixtures:coveringChecks,scope:"integer/rational arithmetic; not NS momentum trajectories, continuum theorem proving, or native CORE SAT",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(audit(),null,2));
