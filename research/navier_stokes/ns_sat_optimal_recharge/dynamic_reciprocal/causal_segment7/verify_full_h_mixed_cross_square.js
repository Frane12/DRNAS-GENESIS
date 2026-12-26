const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))}le(b){return this.sub(b).n<=0n}}const R=x=>x instanceof Q?x:new Q(x);
let checks=0;const ck=x=>{assert(x);checks++};
for(let i=1;i<=128;i++){
 let s=[1,2,3].map((j)=>new Q(i+j,1+j)),z=[1,2,3].map(j=>new Q(i%17-j*4,i+j)),l=[1,2,3].map(j=>new Q(i%13-2*j,j+2)),c=[1,2,3].map(j=>new Q(j*7-i%11,j+i));
 const dot=(a,b)=>a.reduce((r,x,j)=>r.add(x.mul(b[j])),R(0));
 const inv=x=>x.map((v,j)=>v.div(s[j]));const S=x=>x.map((v,j)=>v.mul(s[j]));const shift=z.map((v,j)=>v.add(inv(c)[j].div(2)));const B_i=z.map((v,j)=>v.sub(inv(l)[j].div(2)));
 const Q_old=dot(z,S(z)).mul(2),gamma=dot(c,B_i),newQ=dot(shift,S(shift)),cost=dot(c,inv(c)).div(4).add(dot(c,inv(l)).div(2));
 ck(Q_old.div(2).add(gamma).sub(newQ.sub(cost)).n===0n);
 ck(R(0).le(newQ));ck(R(0).le(Q_old));
 const w=new Q(1,i),mask=new Q(i%7+1,7);const q_revised=Q_old.sub(w.mul(mask).mul(Q_old).div(2)).add(w.mul(mask).mul(newQ));
 ck(Q_old.div(2).le(q_revised));
}
console.log(JSON.stringify({checks,rows:128,exact:"signed relative/mean cross completion, exclusive sector allocation and retained half of Q"}));