// Enumerate sign-words consistent with the exact ordered NS balances.
// This enumerates admissible algebraic labels, NOT realizable NS trajectories.
const S=[-1,0,1],G=[],L=[],F=[];
for(const p of S) for(const y of S) for(const q of S)
  if(p>=y && y>=q && [p,y,q].filter(x=>x===0).length<=1) G.push([p,y,q]);
for(const a of S) for(const g of S) if(a>=g) L.push([a,g]);
for(const p of S) for(const b of S) if(p>=b && !(p===0 && b===0)) F.push([p,b]);
const safe=G.filter(x=>x[2]===-1),growth=L.filter(x=>x[1]===1);
const result={global:G,local:L,spectral:F,nonzeroOutside:G.length*L.length*F.length,nonzeroSafe:safe.length*L.length*F.length,includingZero:1+(G.length+safe.length)*L.length*F.length,outsideGrowing:G.length*growth.length*F.length};
if(G.length!==7||L.length!==6||F.length!==5||result.includingZero!==361||result.outsideGrowing!==35)throw Error("class count");
console.log(JSON.stringify(result,null,2));
