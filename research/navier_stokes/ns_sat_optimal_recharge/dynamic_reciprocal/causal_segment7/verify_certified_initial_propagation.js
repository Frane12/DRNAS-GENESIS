const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}num(){return Number(this.n)/Number(this.d)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);
const q=(a,b)=>new Q(a,b), h=q(1,4000), nu=q(1,46750), eps=q(1,50000000);
function expUpper(x,N=25){let t=R(1),sum=t;for(let i=1;i<=N;i++){t=t.mul(x).div(i);sum=sum.add(t)}return sum.add(t.mul(x).div(N+1).div(R(1).sub(x.div(N+2))))}
const sig=q(1,10).sub(h.mul(18));
const M=R(17),L=R(30);
const a=[[12,22,46,106],[29,89,292,1003],[93,342,1377,5943]];
const e=[q(135,100),q(183,100),q(246,100)];
for(let j=0;j<3;j++)assert(expUpper(q(3*(j+1),10)).le(e[j]));
const Mcalc=a.reduce((s,v,j)=>s.add(R(v[0]).mul(h.pow(j)).mul(e[j])),R(0));
const Lcalc=a.reduce((s,v,j)=>s.add(R(v[1]).mul(h.pow(j)).mul(e[j])),R(0));
assert(Mcalc.le(M));assert(Lcalc.le(L));assert(M.add(eps).le(18));assert(q(95,1000).le(sig));
const rows=[[866,3932,19108,98592],[799,4135,23123,137905],[1627,9011,54135,348641]];
const expco=[4,5,7];
for(let j=0;j<3;j++)assert(expUpper(q(3*(j+4),10)).le(expco[j]));
const resInt=rows.reduce((s,v,j)=>s.add(R(v[0]).mul(expco[j]).mul(h.pow(j+3)).div(j+3)),R(0));
const bound=expUpper(L.mul(h)).mul(resInt);assert(bound.le(eps));
const epsm=[eps,eps.mul(4),eps.mul(64),eps.mul(1700),eps.mul(65536)];
for(let i=1;i<=4;i++)assert(q(i,1).div(q(27,10).mul(q(95,1000))).pow(i).mul(eps).le(epsm[i]));
const Mb=[13,23,47,107,321].map(R);
for(let m=0;m<4;m++){const c=a.reduce((s,v,j)=>s.add(R(v[m]).mul(h.pow(j))),R(0));assert(c.add(epsm[m]).le(Mb[m]))}
const center4=a.reduce((s,v,j)=>s.add(R(v[3]).mul(3*(j+1)).mul(h.pow(j))),R(0));assert(center4.add(epsm[4]).le(Mb[4]));
const comb=[[1],[1,1],[1,2,1]];
const Nbound=(m)=>comb[m].reduce((s,c,j)=>s.add(Mb[j].mul(Mb[m-j+1]).mul(c)),R(0));
const Ne=(m)=>comb[m].reduce((s,c,j)=>s.add(epsm[j].mul(Mb[m-j+1]).add(Mb[j].mul(epsm[m-j+1])).mul(c)),R(0));
const Fb=[0,1,2].map(m=>Nbound(m).add(nu.mul(Mb[m+2])));
const Fe=[0,1,2].map(m=>Ne(m).add(nu.mul(epsm[m+2])));
const epP=epsm[2].mul(Nbound(0)).add(Mb[2].mul(Ne(0)));
const epD=nu.mul(Mb[2].mul(2)).mul(epsm[2]);
const Nt=Fb[0].mul(Mb[1]).add(Mb[0].mul(Fb[1]));
const Nte=Fe[0].mul(Mb[1]).add(Fb[0].mul(epsm[1])).add(epsm[0].mul(Fb[1])).add(Mb[0].mul(Fe[1]));
const errPp=Fe[2].mul(Nbound(0)).add(Fb[2].mul(Ne(0))).add(epsm[2].mul(Nt)).add(Mb[2].mul(Nte));
const rm=[0,1,2].map(m=>rows.reduce((s,v,j)=>s.add(R(v[m]).mul(h.pow(j+2))),R(0)));
const residualPp=rm[2].mul(Nbound(0)).add(Mb[2].mul(rm[0].mul(Mb[1]).add(Mb[0].mul(rm[1]))));
const epPp=errPp.add(residualPp);
const epDp=nu.mul(2).mul(epsm[2].mul(Fb[2]).add(Mb[2].mul(Fe[2])).add(Mb[2].mul(rm[2])));
function fromString(x){let [a,b]=x.split('/');return new Q(a,b??1);}
function interval(poly){let lo=R(0),hi=R(0);poly.forEach((v,j)=>{let a=fromString(v);if(j===0){lo=lo.add(a);hi=hi.add(a)}else if(a.n<0n)lo=lo.add(a.mul(h.pow(j)));else hi=hi.add(a.mul(h.pow(j)))});return [lo,hi]}
const center={"P":["1/4","346915421/71808000","-13419622939139/10071072000000","9838058650771430940659/411310637337600000000","17691925346357892348277243/6555263282568000000000000","-4771903647645974582156310875713831/26151130321924608000000000000000","-202677196699335237259265113573100458151/242067937824895133952000000000000000000"],"D":["1/4000","1121663/17484500000","60361513870961/78470436000000000","50661453086111887/611415480500000000000","231385710157267820828558249/16464196058904000000000000000"],"H":["999/4000","8109040286227/1678512000000","-4904137042874797/3678301687500000","1149819121602823548728517137/48071930738832000000000000","36202785540839382215147699645069/13484176572242376000000000000000","-4771903647645974582156310875713831/26151130321924608000000000000000","-202677196699335237259265113573100458151/242067937824895133952000000000000000000"],"Pprime":["346915421/71808000","-13419622939139/5035536000000","9838058650771430940659/137103545779200000000","17691925346357892348277243/1638815820642000000000000","-4771903647645974582156310875713831/5230226064384921600000000000000","-202677196699335237259265113573100458151/40344656304149188992000000000000000000"],"Dprime":["1121663/17484500000","60361513870961/39235218000000000","151984359258335661/611415480500000000000","231385710157267820828558249/4116049014726000000000000000"],"Hprime":["8109040286227/1678512000000","-4904137042874797/1839150843750000","1149819121602823548728517137/16023976912944000000000000","36202785540839382215147699645069/3371044143060594000000000000000","-4771903647645974582156310875713831/5230226064384921600000000000000","-202677196699335237259265113573100458151/40344656304149188992000000000000000000"]};const errors={P:epP,D:epD,Pprime:epPp,Dprime:epDp};
let certified={};const out={h:h.str(),sigma_end:sig.str(),Mcalc:Mcalc.num(),Lcalc:Lcalc.num(),error_bound:bound.num(),eps:eps.str(),derivative_errors:epsm.map(x=>x.num()),values:{}};
for(let k of Object.keys(errors)){let [lo,hi]=interval(center[k]);let ep=errors[k];certified[k]=[lo.sub(ep),hi.add(ep)];out.values[k]={center:[lo.num(),hi.num()],err:ep.num(),interval:[lo.sub(ep).num(),hi.add(ep).num()],exact_interval:certified[k].map(v=>v.str())};assert(R(0).le(lo.sub(ep)))}
out.values.H={interval:[out.values.P.interval[0]-out.values.D.interval[1],out.values.P.interval[1]-out.values.D.interval[0]]};
out.values.Hprime={interval:[out.values.Pprime.interval[0]-out.values.Dprime.interval[1],out.values.Pprime.interval[1]-out.values.Dprime.interval[0]]};

assert(R(0).le(certified.P[0].sub(certified.D[1])));
assert(R(0).le(certified.Pprime[0].sub(certified.Dprime[1])));
// Shorter local subslab, same initial polynomial and actual full trajectory.
const hs=q(1,100000), es=q(2,1000000000000), sigs=q(1,10).sub(hs.mul(18));
const Rints=rows.reduce((s,v,j)=>s.add(R(v[0]).mul(expco[j]).mul(hs.pow(j+3)).div(j+3)),R(0));
assert(expUpper(L.mul(hs)).mul(Rints).le(es));assert(q(95,1000).le(sigs));
const ems=[es,es.mul(4),es.mul(64),es.mul(1700)];
const diff=a[0].map((_,m)=>R(a[1][m]).mul(hs).add(R(a[2][m]).mul(hs.pow(2))).add(ems[m]));
assert(diff[0].le(q(291,1000000)));assert(diff[1].le(q(891,1000000)));assert(diff[3].le(q(10031,1000000)));
const dxU=q(16,1000000),dxV=q(51,1000000);
assert(hs.mul(q(3,2).add(diff[0])).mul(expUpper(R(22).mul(hs))).le(dxU));
assert(hs.mul(R(5).add(diff[0])).mul(expUpper(R(22).mul(hs))).le(dxV));
const dx=dxU.add(dxV);
const dT=diff[1].mul(2).add(dx.mul(46));assert(dT.le(q(5,1000)));
const dK=diff[1].mul(45).mul(2).add(dx.mul(2024));assert(dK.le(q(216,1000)));
const epGammaP=q(5,1000).mul(6).add(q(24,10).mul(q(216,1000))).add(q(5,1000).mul(q(216,1000)));
assert(epGammaP.le(q(6,10)));
const ddG=q(6005,1000).mul(dT),dlap=diff[3].mul(2).add(dx.mul(318));
const dDT=ddG.add(dK).add(nu.mul(dlap));assert(dDT.le(q(25,100)));
const eGamma=q(5,1000).mul(R(27).add(q(25,100))).add(q(24,10).mul(q(25,100)));
assert(eGamma.le(q(75,100)));
const duv=diff[0].mul(2).add(dx.mul(22));assert(duv.le(q(21,10000)));
const dn=dx.mul(2).div(q(22,10).sub(dx)),dKn=dn.mul(6);
const epB=duv.mul(16).mul(q(13,4)).mul(q(421,100)).add(R(27).mul(dKn).mul(q(421,100))).add(R(27).mul(q(13,4)).mul(duv));
assert(epB.le(q(7,10)));
const epS=epB.div(q(219,100).pow(3)).add(R(369).mul(3).mul(dx).div(q(219,100).pow(4)));assert(epS.le(q(8,100)));
// Exact initial S expression (q_n p_n may have either sign).
const piLo=q(314,100),piHi=q(22,7),sqLo=q(1414,1000),sqHi=q(1415,1000);
const eLo=R(2).div(R(1).add(sqHi)),eHi=R(2).div(R(1).add(sqLo));
const blo=q(250,12).add(q(375,4)).sub(q(39,4).mul(eHi)),bhi=q(250,12).add(q(375,4)).sub(q(39,4).mul(eLo));
const Slo=blo.mul(2).mul(sqLo).div(piHi.pow(3)),Shi=bhi.mul(2).mul(sqHi).div(piLo.pow(3));
assert(q(96,10).le(Slo));assert(Shi.le(q(99,10)));
assert(q(219,100).le(piLo.div(sqHi).sub(dx)));
assert(q(24,10).pow(2).le(R(6)) && q(23,4).le(q(24,10).pow(2))); // |T0|²=23/4
out.short_local={h:hs.str(),error_bound:expUpper(L.mul(hs)).mul(Rints).num(),P_Gamma0:'1847/240',P_Gamma_error:epGammaP.num(),GammaPrime0:'8915039/1122000',GammaPrime_error:eGamma.num(),S0_rough_interval:[9.6,9.9],S_error:epS.num(),S_interval:[9.52,9.98],note:"S0 rough interval via pi∈(3.14,22/7), sqrt2∈(1.414,1.415); no S′ sign claimed."};
console.log(JSON.stringify(out,null,2));
