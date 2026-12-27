const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}num(){return Number(this.n)/Number(this.d)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);

const q=(a,b)=>new Q(a,b);
const A=[[12,22,46,106,318],[29,89,292,1003,6018],[93,342,1377,5943,53487],[289,1311,6370,32864,394368],[10072,68846,489807,4510388,51744010]];
const rows=[[1143293,10117818,103079396],[3113703,31287102,348716273],[10226181,110071510,1300819694],[33100886,386227075,4876566331],[693416912,9673107820,146592386102]];
function expUpper(x,N=25){let t=R(1),sum=t;for(let i=1;i<=N;i++){t=t.mul(x).div(i);sum=sum.add(t)}return sum.add(t.mul(x).div(N+1).div(R(1).sub(x.div(N+2))))}
function ceilTo(x,d){return new Q((x.n*BigInt(d)+x.d-1n)/x.d,BigInt(d))}
// Derive and verify component norm majorants from independently audited a0..a3
const Bn=(n,k)=>{let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return b};
const am=(j,m)=>m<=3?R(A[j][m]):R(A[j][3]).mul(R(3*(j+1)).pow(m-3));
const bil=(i,j,m)=>Array.from({length:m+1},(_,l)=>am(i,l).mul(am(j,m-l+1)).mul(Bn(m,l))).reduce((a,b)=>a.add(b),R(0));
for(let m=0;m<=4;m++){const c=am(3,m+2).div(46750).add(Array.from({length:4},(_,i)=>bil(i,3-i,m)).reduce((a,b)=>a.add(b),R(0))).div(4);assert(c.le(R(A[4][m])))}
for(let n=4;n<=8;n++)for(let m=0;m<=2;m++){let c=n===4?(m+2===4?R(A[4][4]):am(4,m+2)).div(46750):R(0);for(let i=0;i<=4;i++)if(n-i>=0&&n-i<=4)c=c.add(bil(i,n-i,m));assert(c.le(rows[n-4][m]))}
const end=q(4,1000),M=R(18),L=R(32),s0=q(1,10),speed=R(19),sigma=s0.sub(speed.mul(end));
const Mcalc=A.reduce((s,v,j)=>s.add(R(v[0]).mul(end.pow(j)).mul(expUpper(s0.mul(3*(j+1))))),R(0));
const Lcalc=A.reduce((s,v,j)=>s.add(R(v[1]).mul(end.pow(j)).mul(expUpper(s0.mul(3*(j+1))))),R(0));
assert(Mcalc.le(M));assert(Lcalc.le(L));assert(R(0).le(sigma));
function propagate(a,b,Ra){let I=rows.reduce((s,v,j)=>s.add(R(v[0]).mul(expUpper(s0.mul(3*(j+6)))).mul(b.pow(j+5).sub(a.pow(j+5))).div(j+5)),R(0));return ceilTo(expUpper(L.mul(b.sub(a))).mul(Ra.add(I)),1000000000000000)}
let Rs=R(0),start=R(0),trace=[];for(let k=1;k<=4;k++){let stop=q(k,1000),next=propagate(start,stop,Rs);assert(M.add(next).le(speed));trace.push({t:stop.num(),sigma:s0.sub(speed.mul(stop)).num(),Rstart:Rs.str(),Rend:next.str(),Rend_float:next.num()});Rs=next;start=stop}

const rows2=[[866,3932,19108,98592],[799,4135,23123,137905],[1627,9011,54135,348641]],nu=q(1,46750);
function fromFrac(x){let [a,b]=x.split('/');return new Q(a,b)}
const poly={"P":["1/4","346915421/71808000","-13419622939139/10071072000000","9838058650771430940659/411310637337600000000","17691925346357892348277243/6555263282568000000000000","-4771903647645974582156310875713831/26151130321924608000000000000000","-202677196699335237259265113573100458151/242067937824895133952000000000000000000"],"D":["1/4000","1121663/17484500000","60361513870961/78470436000000000","50661453086111887/611415480500000000000","231385710157267820828558249/16464196058904000000000000000"],"H":["999/4000","8109040286227/1678512000000","-4904137042874797/3678301687500000","1149819121602823548728517137/48071930738832000000000000","36202785540839382215147699645069/13484176572242376000000000000000","-4771903647645974582156310875713831/26151130321924608000000000000000","-202677196699335237259265113573100458151/242067937824895133952000000000000000000"],"Pprime":["346915421/71808000","-13419622939139/5035536000000","9838058650771430940659/137103545779200000000","17691925346357892348277243/1638815820642000000000000","-4771903647645974582156310875713831/5230226064384921600000000000000","-202677196699335237259265113573100458151/40344656304149188992000000000000000000"],"Dprime":["1121663/17484500000","60361513870961/39235218000000000","151984359258335661/611415480500000000000","231385710157267820828558249/4116049014726000000000000000"],"Hprime":["8109040286227/1678512000000","-4904137042874797/1839150843750000","1149819121602823548728517137/16023976912944000000000000","36202785540839382215147699645069/3371044143060594000000000000000","-4771903647645974582156310875713831/5230226064384921600000000000000","-202677196699335237259265113573100458151/40344656304149188992000000000000000000"]};function fromString(x){let [a,b]=x.split('/');return new Q(a,b??1);}
function interval(poly,t0,t1){let lo=R(0),hi=R(0);poly.forEach((v,j)=>{let a=fromString(v);let x=a.mul(t0.pow(j)),y=a.mul(t1.pow(j));lo=lo.add(x.le(y)?x:y);hi=hi.add(x.le(y)?y:x)});return [lo,hi]}

const diag=[];
for(const slab of trace){
 const t0=q(Math.round((slab.t-.001)*1000),1000),t1=q(Math.round(slab.t*1000),1000),R0=fromFrac(slab.Rstart),R1=fromFrac(slab.Rend),sig=s0.sub(speed.mul(t1));
 // distance from actual continuum solution to *diagnostic* quadratic center, not propagation reset
 const err4=[R1,...[1,2,3,4].map(m=>q(m,1).div(q(27,10).mul(sig)).pow(m).mul(R1))];
 const epsm=err4.map((e,m)=>e.add(R(A[3][m]).mul(t1.pow(3))).add(R(A[4][m]).mul(t1.pow(4))));
 const Mb=epsm.map((e,m)=>ceilTo(A.slice(0,3).reduce((s,v,j)=>s.add(R(v[m]).mul(t1.pow(j))),R(0)).add(e),1));
  const comb=[[1],[1,1],[1,2,1]];
 const Nb=m=>comb[m].reduce((s,c,j)=>s.add(Mb[j].mul(Mb[m-j+1]).mul(c)),R(0));
 const Ne=m=>comb[m].reduce((s,c,j)=>s.add(epsm[j].mul(Mb[m-j+1]).add(Mb[j].mul(epsm[m-j+1])).mul(c)),R(0));
 const Fb=[0,1,2].map(m=>Nb(m).add(nu.mul(Mb[m+2]))),Fe=[0,1,2].map(m=>Ne(m).add(nu.mul(epsm[m+2])));
 const epP=epsm[2].mul(Nb(0)).add(Mb[2].mul(Ne(0))),epD=nu.mul(Mb[2].mul(2)).mul(epsm[2]);
 const Nt=Fb[0].mul(Mb[1]).add(Mb[0].mul(Fb[1])),Nte=Fe[0].mul(Mb[1]).add(Fb[0].mul(epsm[1])).add(epsm[0].mul(Fb[1])).add(Mb[0].mul(Fe[1]));
 const rm=[0,1,2].map(m=>rows2.reduce((s,v,j)=>s.add(R(v[m]).mul(t1.pow(j+2))),R(0)));
 const epPp=Fe[2].mul(Nb(0)).add(Fb[2].mul(Ne(0))).add(epsm[2].mul(Nt)).add(Mb[2].mul(Nte)).add(rm[2].mul(Nb(0))).add(Mb[2].mul(rm[0].mul(Mb[1]).add(Mb[0].mul(rm[1]))));
 const epDp=nu.mul(2).mul(epsm[2].mul(Fb[2]).add(Mb[2].mul(Fe[2])).add(Mb[2].mul(rm[2])));
 const errors={P:epP,D:epD,Pprime:epPp,Dprime:epDp},bounds={};
 for(let k of Object.keys(errors)){let [lo,hi]=interval(poly[k],t0,t1);bounds[k]=[lo.sub(errors[k]),hi.add(errors[k])]}
 const H=[bounds.P[0].sub(bounds.D[1]),bounds.P[1].sub(bounds.D[0])],Hp=[bounds.Pprime[0].sub(bounds.Dprime[1]),bounds.Pprime[1].sub(bounds.Dprime[0])];
 diag.push({a:t0.num(),b:t1.num(),sigma:sig.num(),Rstart:R0.str(),Rend:R1.str(),H:H.map(x=>x.num()),Hprime:Hp.map(x=>x.num()),H_positive:R(0).le(H[0]),Hprime_positive:R(0).le(Hp[0])});

}
console.log(JSON.stringify({Mcalc:Mcalc.num(),Lcalc:Lcalc.num(),trace,diag},null,2));