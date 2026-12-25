const fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const s=fs.readFileSync(path.join(__dirname,'verify_certified_initial_propagation.js'),'utf8');
const c=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),res=JSON.parse(fs.readFileSync(process.argv[3],'utf8')).filter(x=>x.order===2);
let checks=0,assert=x=>{checks++;if(!x)throw Error('mismatch')};
const parse=x=>{let [a,b='1']=x.toString().split('/');return [BigInt(a),BigInt(b)]};
const le=(x,y)=>{let [a,b]=parse(x),[z,w]=parse(y);return a*w<=z*b};
const eq=(x,y)=>le(x,y)&&le(y,x);
const mul=(x,n)=>{let [a,b]=parse(x);return (a*BigInt(n))+'/'+b};
const loceil=(x,y)=>le(x,y)&&!le(x,y-1);
const ac=JSON.parse(s.match(/const a=(\[\[.*?\]\]);/)[1]),rr=JSON.parse(s.match(/const rows=(\[\[.*?\]\]);/)[1]),pp=JSON.parse(s.match(/const center=(\{.*?\});const errors/)[1]);
for(let i=0;i<3;i++)for(let m=0;m<4;m++){assert(ac[i][m]===c.initial_coefficient_weighted_norms[i].ceil[m]);assert(loceil(c.initial_coefficient_weighted_norms[i].weighted[m],ac[i][m]));assert(rr[i][m]===res[i].ceil_pure[m]);assert(loceil(res[i].weighted_m[m],rr[i][m]));}
for(let k of Object.keys(pp))for(let i in pp[k])assert(eq(pp[k][i],c.quadratic_center_polynomials[k][i]));
for(let k of ['P','D','H'])for(let i=1;i<pp[k].length;i++)assert(eq(mul(pp[k][i],i),pp[k+'prime'][i-1]));
let n=0,out;
vm.runInNewContext(s,{require:()=>cond=>{n++;if(!cond)throw Error('replay assertion')},console:{log:x=>out=JSON.parse(x)}});
console.log(JSON.stringify({archive_exact_checks:checks,js_assertions:n,results:out},null,2));