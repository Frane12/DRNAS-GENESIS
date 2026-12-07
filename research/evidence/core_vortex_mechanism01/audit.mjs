// Node.js, run: node audit.mjs /path/to/PR296/csv-directory
import fs from 'node:fs';
import path from 'node:path';
function audit(csv){
 const [head,...lines]=csv.trim().split(/\r?\n/);const keys=head.split(",");
 const rows=lines.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[keys[i],v])));
 const rate=r=>({a:+r.stretch/+r.peak,d:-r.viscous/r.peak,M:+r.peak,r:+r.r50,h:+r.h50,t:+r.t});
 const init=rate(rows[0]); const i=rows.findIndex((r,i)=>i>0&&+r.net<=0);if(i<1)throw Error("no crossing");
 const b=rate(rows[i]),p=rate(rows[i-1]);const f=(p.a-p.d)/((p.a-p.d)-(b.a-b.d)); const at={}; for(const k of Object.keys(p))at[k]=p[k]+f*(b[k]-p[k]);
 const dec=s=>{let [m,e="0"]=s.toLowerCase().split("e");let [a,b=""]=m.split(".");let n=BigInt(a+b),k=b.length-Number(e);return k<0?[n*10n**BigInt(-k),1n]:[n,10n**BigInt(k)]};
 const rat=(x,y)=>{const [a,b]=dec(x),[c,d]=dec(y);return [a*d,b*c]};
 const le=(x,y)=>x[0]*y[1]<=y[0]*x[1];
 function truth(r){const aa=[rat(rows[0].stretch,rows[0].peak),rat(r.stretch,r.peak)],dd=[rat(String(r0neg(rows[0].viscous)),rows[0].peak),rat(String(r0neg(r.viscous)),r.peak)];return [0,1,2,3].map(mask=>({A:!!(mask&1),D:!!(mask&2),nonGrowth:le(aa[mask&1],dd[(mask>>1)&1])}));}
 function r0neg(s){return s.startsWith("-")?s.slice(1):"-"+s;}
 const table=truth(rows[i]);const post=rows.slice(i).map(r=>({t:+r.t,table:truth(r)}));
 const firstA=post.find(r=>r.table[1].nonGrowth)?.t??null,firstD=post.find(r=>r.table[2].nonGrowth)?.t??null;
 let IA=0,ID=0;for(let j=1;j<=i;j++){let x=rate(rows[j-1]),y=rate(rows[j]);IA+=(y.t-x.t)*(x.a+y.a)/2;ID+=(y.t-x.t)*(x.d+y.d)/2;}
 const changeA=init.a-at.a,changeD=at.d-init.d;
 return {rows:rows.length,initial:init,turn:at,bracket:[p.t,b.t],atFirstNonpositive:b,rateGapClosure:{strain:changeA,diffusion:changeD,strainFraction:changeA/(changeA+changeD)},frozenRateSAT:table,firstStrainOnlyNonGrowth:firstA,firstDiffusionOnlyNonGrowth:firstD,integralToFirstNonpositive:{IA,ID,logM:Math.log(b.M/init.M),error:IA-ID-Math.log(b.M/init.M)},maxHighEnstrophyFraction:Math.max(...rows.map(r=>+r.high_enstrophy_fraction)),last:rate(rows.at(-1)),peakMatchesBoxMax:rows.every(r=>Math.abs(+r.peak-+r.box_max)<1e-8*(1+ +r.peak))};
}
const names=["radius_64.csv","radius_64_dt_half.csv","radius_96.csv","radius_96_turn.csv"];
console.log(JSON.stringify(Object.fromEntries(names.map(n=>[n,audit(fs.readFileSync(path.join(process.argv[2],n),'utf8'))])),null,2));
