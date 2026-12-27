// Run from repository root with the five JSON files (paths arguments) in order.
// No target-time future samples enter any forecast. Cutoffs are retrospective.
const fs=require('fs');const [oldPath,newPath,rowPath,forcedPath,outPath]=process.argv.slice(2);
const o=JSON.parse(fs.readFileSync(oldPath)).filter(r=>r.j===1).map(r=>({t:r.t,terms:[r.N,r.P,r.V],rate:r.rate,native:r.nativeRate}));
const n=JSON.parse(fs.readFileSync(newPath)).rows;
const gr=n.map(r=>({t:r.t,terms:[r.self,r.pressure,r.visc_direct],rate:r.grad_rate,native:r.grad_rate_native}));
const s=n.map(r=>({t:r.t,terms:[r.crit_pressure,r.crit_visc,r.crit_ang,r.crit_geom-r.crit_ang],rate:r.crit_rate,native:r.crit_rate_native})); // geometry already includes angle
const d=JSON.parse(fs.readFileSync(rowPath));const row=d.rows.map(r=>Object.fromEntries(d.columns.map((k,j)=>[k,r[j]]))).map(r=>({t:r.t,terms:[r.P,r.Vforce,r.Gkern],rate:r.mat_rate,native:r.mat_rate_galerkin}));
const m=r=>r.terms.reduce((a,b)=>a+b,0)/r.terms.reduce((a,b)=>a+Math.abs(b),0);
function pred(data,t,key){let i=data.findLastIndex(r=>r.t<=t+1e-10);if(i<1)return null;let a=data[i-1],b=data[i];let f=key==='m'?m:r=>r[key],v=f(b),slope=(v-f(a))/(b.t-a.t);return {t:b.t,m:v,slope,pred:v*slope<0?b.t-v/slope:null}}
function bracket(data,key,dir){let f=key==='m'?m:r=>r[key];for(let i=1;i<data.length;i++){if((dir==='down'&&f(data[i-1])>0&&f(data[i])<=0)||(dir==='up'&&f(data[i-1])<0&&f(data[i])>=0))return [data[i-1].t,data[i].t]}return null}
const cases=[{name:'old-Gamma',data:o,dir:'down',cut:[.301,.302,.304,.305]},{name:'new-Gamma',data:gr,dir:'down',cut:[.32,.34,.36,.37,.378]},{name:'new-S',data:s,dir:'up',cut:[.32,.34,.35,.354]},{name:'row480-S',data:row,dir:'down',cut:[.4,.6,.8,.9,1,1.015]}];
for(const {data} of cases)for(const r of data)if(Math.abs(r.terms.reduce((a,b)=>a+b,0)-r.rate)>1e-7*Math.max(1,Math.abs(r.rate)))throw Error('signed budget mismatch');
let out=cases.map(x=>({name:x.name,bracket:bracket(x.data,'m',x.dir),nativeBracket:bracket(x.data,'native',x.dir),forecasts:x.cut.map(t=>({cut:t,normalized:pred(x.data,t,'m'),raw:pred(x.data,t,'rate')}))}));
const f=JSON.parse(fs.readFileSync(forcedPath)).results[0].rows;const fm=r=>(r.P+r.force_enstrophy-r.D)/(Math.abs(r.P)+Math.abs(r.force_enstrophy)+Math.abs(r.D));
out.push({name:'forced-TG-H-total-control',bracket:[3,4],forecasts:[2,3].map(t=>{let i=f.findIndex(r=>r.t===t),a=f[i-1],b=f[i];let sm=(fm(b)-fm(a))/(b.t-a.t),sr=(b.H_total-a.H_total)/(b.t-a.t);return {cut:t,normalized:{pred:fm(b)*sm<0?t-fm(b)/sm:null,value:fm(b),slope:sm},raw:{pred:b.H_total*sr<0?t-b.H_total/sr:null,value:b.H_total,slope:sr},exact_actual_Hprime:{pred:b.H_total*b.Hprime_full<0?t-b.H_total/b.Hprime_full:null,value:b.H_total,slope:b.Hprime_full}}})});
console.log(JSON.stringify(out,null,2));if(outPath)fs.writeFileSync(outPath,JSON.stringify(out,null,2));
