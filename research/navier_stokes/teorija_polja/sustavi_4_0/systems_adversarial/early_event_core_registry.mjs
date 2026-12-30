// Exact sign abstraction for the undivided early signal F2=Z*Ydot-2*Y^2.
// This is an algebraic CORE registry, not full NS realizability or a sampling gate.
const S=[-1,0,1], labels=[], allowed=[], rejected=[];
const sign=x=>Math.sign(x);
for(const y of S) for(const q of S) for(const f of S){
 const ok=y===0 ? f===q : q<=0 ? f===-1 : true;
 const row={y,q,f,id:`EJ/Y${y}/Q${q}/F${f}`,status:ok?"SAT_NECESSARY":"UNSAT_EXACT_IDENTITY"};
 labels.push(row);(ok?allowed:rejected).push(row);
}
// Every allowed abstract sign word has a rational scalar witness, not necessarily an NS field.
for(const a of allowed){
 let witness=null;
 for(const z of [1,2,3])for(const y of [-2,-1,0,1,2])for(const q of [-3,-2,-1,0,1,2,3,4,8]){
  if(sign(y)===a.y&&sign(q)===a.q&&sign(z*q-2*y*y)===a.f)witness={z,y,q,F2:z*q-2*y*y};
 }
 if(!witness)throw Error("missing algebraic witness "+a.id);a.scalarWitness=witness;
}
if(labels.length!==27||allowed.length!==13||rejected.length!==14)throw Error("count");
// For a continuous positive-Y component, beta=Z*Ydot/Y^2 takes real values.
// Adjacent cells, including exact threshold cells; observed finite time steps may skip cells.
const positiveOrder=[
 {id:"RAW_NEGATIVE",interval:"beta<0",y:1,q:-1,f:-1},
 {id:"RAW_ZERO",interval:"beta=0",y:1,q:0,f:-1},
 {id:"SLOWING_ACCELERATION",interval:"0<beta<2",y:1,q:1,f:-1},
 {id:"EARLY_ZERO",interval:"beta=2",y:1,q:1,f:0},
 {id:"NORMALIZED_GROWTH",interval:"beta>2",y:1,q:1,f:1}
];
const edges=[];for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(Math.abs(i-j)<=1)edges.push([i,j]);
function reachable(block){const reached=new Set([4]);let old=-1;while(old!==reached.size){old=reached.size;for(const [i,j]of edges)if(reached.has(i)&&!block.includes(j))reached.add(j)}return reached}
if(reachable([3]).has(0)||reachable([1]).has(0)||!reachable([]).has(0))throw Error("crossing order");
const registry={version:"EJ-v1-half-norm",scope:"instantaneous identity, continuous positive-Y component",domain:"smooth unforced incompressible R3 or periodic",normalization:"E=||u||²/2,Z=||grad u||²/2,Y=Z',Q=Y',F2=ZQ-2Y²",status:"GLOBAL_REGULARITY_OPEN",allowed,rejected,positiveOrder,edges,
 eventAxes:{entry:["INITIAL_OR_TRUNCATED","FROM_Y_ZERO"],completion:["OPEN_PREFIX","END_Y_ZERO"],count:"same actual history, retain all returns",rule:"no promotion of sampled sign word to continuous trajectory"},
 requiredOpen:["cumulative H peak regeneration","finite tail H upper bound or another proved continuation criterion","actual full signed Y'' rate","spatial and temporal continuum gates"],
 protectedReserve:"3/4 D3 untouched"};
console.log(JSON.stringify(registry,null,2));
