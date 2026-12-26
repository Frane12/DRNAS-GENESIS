const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}num(){return Number(this.n)/Number(this.d)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);

const q=(a,b)=>new Q(a,b),nu=q(1,46750),ceil=x=>(x.n+x.d-1n)/x.d;
function from(x){let [a,b='1']=x.toString().split('/');return new Q(a,b)}
function expUpper(x,N=40){if(!x.le(N+1))throw Error('exp remainder outside scope');let t=R(1),sum=t;for(let i=1;i<=N;i++){t=t.mul(x).div(i);sum=sum.add(t)}return sum.add(t.mul(x).div(N+1).div(R(1).sub(x.div(N+2))))}
const fac=[1,1,2,6,24];
function weight(x,s,j=0){let m=x.ceil.length-1-j,rad=R(x.radius),z=s.mul(rad),sum=R(0),poly=R(0);for(let l=0;l<m;l++){sum=sum.add(R(x.ceil[l+j]).mul(s.pow(l)).div(fac[l]));poly=poly.add(z.pow(l).div(fac[l]));}return R(ceil(sum.add(R(x.ceil[m+j]).mul(expUpper(z).sub(poly)).div(rad.pow(m)))))}
const sum=(arr)=>arr.reduce((s,x)=>s.add(x),R(0));
function rng(poly,h){let lo=from(poly[0]),hi=lo;for(let i=1;i<poly.length;i++){let c=from(poly[i]).mul(h.pow(i));if(c.n<0n)lo=lo.add(c);else hi=hi.add(c)}return [lo,hi]}

function conv(x,y){let z=Array.from({length:x.length+y.length-1},()=>R(0));for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)z[i+j]=z[i+j].add(x[i].mul(y[j]));return z}
function addp(x,y){return Array.from({length:Math.max(x.length,y.length)},(_,i)=>(x[i]||R(0)).add(y[i]||R(0)))}
function scp(x,z){return x.map(v=>v.mul(z))}
function calc(data,h,s,hp){
 let a=data.a,b=data.r, M=sum(a.map((x,j)=>weight(x,s).mul(h.pow(j)))),L=R(ceil(sum(a.map((x,j)=>weight(x,s,1).mul(h.pow(j)))))),mu=Number(ceil(M)+1n),se=s.sub(h.mul(mu));if(se.n<=0n)throw Error('radius lost');
 let rInt=sum(b.map(x=>weight(x,s).mul(h.pow(x.n+1)).div(x.n+1))),R0=expUpper(L.mul(h)).mul(rInt),tube=q(ceil(R0.mul(q(101,100)).mul(1000000000000n)),1000000000000n);if(!M.add(tube).le(mu))throw Error('tube too big');
 let ep=[tube,...[1,2,3,4,5].map(m=>tube.mul(R(m).div(q(27,10).mul(se)).pow(m)))],U=ep.map((v,m)=>v.add(sum(a.map((x,j)=>R(m<=4?x.ceil[m]:x.ceil[4]*x.radius).mul(h.pow(j))))));let comb=[[1],[1,1],[1,2,1],[1,3,3,1]],B=(m,X,Y)=>sum(comb[m].map((c,j)=>X[j].mul(Y[m-j+1]).mul(c))),Be=(m,Xex,Yex,X,Y)=>sum(comb[m].map((c,j)=>Xex[j].mul(Y[m-j+1]).add(X[j].mul(Yex[m-j+1])).mul(c)));
 let F=[0,1,2,3].map(m=>B(m,U,U).add(nu.mul(U[m+2]))),df=[0,1,2,3].map(m=>Be(m,ep,ep,U,U).add(nu.mul(ep[m+2])));
 let ev=U[1].pow(2).mul(ep[1]).mul(F[1]).mul(3).add(U[1].pow(3).mul(df[1])).mul(8);
 ev=ev.add(nu.mul(2).mul(df[3].mul(U[1].pow(2)).add(F[3].mul(U[1]).mul(ep[1]).mul(2)).add(ep[3].mul(F[1]).mul(U[1]).add(U[3].mul(df[1]).mul(U[1])).add(U[3].mul(F[1]).mul(ep[1])).mul(2))));
 ev=ev.add(nu.pow(2).mul(4).mul(ep[3].mul(F[3]).add(U[3].mul(df[3]))));
 ev=ev.add(nu.mul(2).mul(df[2].mul(B(2,U,U)).add(F[2].mul(Be(2,ep,ep,U,U))).add(ep[2].mul(B(2,F,U).add(B(2,U,F)))).add(U[2].mul(Be(2,df,ep,F,U).add(Be(2,ep,df,U,F))))));
 let rm=[0,1,2,3].map(m=>sum(b.map(x=>R(x.ceil[m]).mul(h.pow(x.n)))));
 let res=U[1].pow(3).mul(rm[1]).mul(8).add(nu.mul(2).mul(rm[3].mul(U[1].pow(2)).add(U[3].mul(U[1]).mul(rm[1]).mul(2)))).add(nu.mul(2).mul(rm[2].mul(B(2,U,U)).add(U[2].mul(B(2,rm,U).add(B(2,U,rm)))))).add(nu.pow(2).mul(4).mul(U[3]).mul(rm[3]));
 // absolute omitted high time coefficients of exact H′(v(t)) via full polynomial majorant, not discarded spatial frequencies.
 let m=[0,1,2,3].map(i=>a.map(x=>R(x.ceil[i]))),quart=conv(conv(m[1],m[1]),conv(m[1],m[1])),visc=scp(conv(m[3],conv(m[1],m[1])),nu.mul(2)),b2=addp(addp(conv(m[0],m[3]),scp(conv(m[1],m[2]),R(2))),conv(m[2],m[1])),dn=scp(conv(m[2],b2),nu.mul(2)),dv=scp(conv(m[3],m[3]),nu.pow(2).mul(2)),tail=addp(addp(scp(quart,R(2)),visc),addp(dn,dv));
 let hpcoef=hp.parts.Hprime,cut=hpcoef.length,tailerr=sum(tail.slice(cut).map((v,j)=>v.mul(j+cut).mul(h.pow(j+cut-1))));
 let p=hpcoef.slice(1).map((v,i)=>from(v).mul(i+1).str()),[lo,hi]=rng(p,h),err=ev.add(res).add(tailerr),lo1=lo.sub(err),hi1=hi.add(err);if(hi1.n>=0n)throw Error('Hsecond sign not enclosed '+hi1.num());
 return {h:h.str(),sigma0:s.str(),sigma_end:se.str(),tube:tube.str(),mu,M:M.num(),L:L.num(),state_direction_error:ev.num(),center_residual_correction:res.num(),high_time_coefficient_tail:tailerr.num(),center_low_interval:[lo.num(),hi.num()],Hsecond_interval:[lo1.num(),hi1.num()],Hsecond_exact:[lo1.str(),hi1.str()]};
}
const fs=require('node:fs');const data=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),hp=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));console.log(JSON.stringify(calc(data,from(process.argv[4]),from(process.argv[5]),hp),null,2));
