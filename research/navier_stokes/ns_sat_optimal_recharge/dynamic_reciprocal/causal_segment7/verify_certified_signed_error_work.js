const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}num(){return Number(this.n)/Number(this.d)}str(){return this.n+'/'+this.d}}const R=x=>x instanceof Q?x:new Q(x);

const q=(a,b)=>new Q(a,b);
const A=[[12,22,46,106,262],[29,89,292,1003,3591],[93,342,1377,5943,27167],[289,1311,6370,32864,178868],[1001,5264,29595,176388,1107123]], support=[3,5,8,11,14],rsupport=[17,19,22,25,28];
const rows=[[18019,108035,689096,4645453],[17390,118269,851900,6461030],[54810,387878,2936352,23573574],[103836,807281,6721673,59292289],[238866,1877567,16110271,148329103]];
function expUpper(x,N=25){let t=R(1),sum=t;for(let i=1;i<=N;i++){t=t.mul(x).div(i);sum=sum.add(t)}return sum.add(t.mul(x).div(N+1).div(R(1).sub(x.div(N+2))))}
function ceilTo(x,d){return new Q((x.n*BigInt(d)+x.d-1n)/x.d,BigInt(d))}
const end=q(6,1000),s0=q(1,5);
const Mcalc=A.reduce((s,v,j)=>s.add(R(v[0]).mul(end.pow(j)).mul(expUpper(s0.mul(support[j])))),R(0));
const Lcalc=A.reduce((s,v,j)=>s.add(R(v[1]).mul(end.pow(j)).mul(expUpper(s0.mul(support[j])))),R(0));
const M=ceilTo(Mcalc,1),L=ceilTo(Lcalc,1),speed=M.add(1),sigma=s0.sub(speed.mul(end));
assert(Mcalc.le(M));assert(Lcalc.le(L));assert(R(0).le(sigma));
function propagate(a,b,Ra){let sa=s0.sub(speed.mul(a)),I=rows.reduce((s,v,j)=>s.add(R(v[0]).mul(expUpper(sa.mul(rsupport[j]))).mul(b.pow(j+5).sub(a.pow(j+5))).div(j+5)),R(0));return ceilTo(expUpper(L.mul(b.sub(a))).mul(Ra.add(I)),1000000000000000)}
let Rs=R(0),start=R(0),trace=[];for(let k=1;k<=6;k++){let stop=q(k,1000),next=propagate(start,stop,Rs);assert(M.add(next).le(speed));trace.push({t:stop.num(),sigma:s0.sub(speed.mul(stop)).num(),Rstart:Rs.str(),Rend:next.str(),Rend_float:next.num()});Rs=next;start=stop}


const nu=q(1,46750);
function fromFrac(x){let [a,b]=x.split('/');return new Q(a,b)}
let t0=R(0),diff=R(0),rw=R(0),absolute=R(0),out=[];
for(let slab of trace){
 const t1=q(Math.round(slab.t*1000),1000),R1=fromFrac(slab.Rend),sig=s0.sub(speed.mul(t1)),h=t1.sub(t0);
 const d=nu.mul(h).mul(R1.div(q(27,10).mul(sig)).pow(2));diff=diff.add(d);
 const ri=rows.reduce((s,v,j)=>s.add(R(v[0]).mul(t1.pow(j+5).sub(t0.pow(j+5))).div(j+5)),R(0));rw=rw.add(R1.mul(ri));
 const L1=A.reduce((s,v,j)=>s.add(R(v[1]).mul(t1.pow(j))),R(0));
 absolute=absolute.add(h.mul(L1).mul(R1.pow(2)));
 const E=R1.pow(2).div(2);
 out.push({t:slab.t,error:R1.str(),diff:diff.str(),residualWork:rw.str(),upper:E.add(diff).add(rw).str(),lower:rw.neg().str(),float:[rw.neg().num(),E.add(diff).add(rw).num()],absUpper:absolute.num()});
 t0=t1;
}
console.log(JSON.stringify({out},null,2));