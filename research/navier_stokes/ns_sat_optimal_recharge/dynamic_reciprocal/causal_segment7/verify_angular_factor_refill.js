const assert=require("node:assert/strict");const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){b=R(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}neg(){return new Q(-this.n,this.d)}sub(b){return this.add(R(b).neg())}mul(b){b=R(b);return new Q(this.n*b.n,this.d*b.d)}div(b){b=R(b);return new Q(this.n*b.d,this.d*b.n)}le(b){return this.sub(b).n<=0n}}const R=x=>x instanceof Q?x:new Q(x),sum=x=>x.reduce((a,b)=>a.add(b),R(0)),dot=(a,b)=>sum(a.map((x,j)=>R(x).mul(b[j]))),scale=(a,s)=>a.map(x=>R(x).mul(s)),plus=(a,b)=>a.map((x,j)=>R(x).add(b[j])),sub=(a,b)=>a.map((x,j)=>R(x).sub(b[j]));let seed=20261225n;const rand=()=>{seed=(1103515245n*seed+12345n)%2147483648n;return seed};const int=()=>R(rand()%19n-9n),pos=()=>new Q(rand()%19n+1n,rand()%13n+1n);const unit=()=>{const p=int(),q=int(),den=R(1).add(p.mul(p)).add(q.mul(q));return [p.mul(2).div(den),q.mul(2).div(den),R(1).sub(p.mul(p)).sub(q.mul(q)).div(den)]};const eq=(a,b)=>assert.equal(a.sub(b).n,0n);
for(let i=0;i<512;i++){
 const d=scale(unit(),pos()),m=unit(),a=pos(),s=R(rand()%21n).div(10),z=plus(scale(d,a),scale(m,a.mul(s).mul(dot(m,d)))),n=unit(),rho=pos();
 const J=dot(d,z),p=dot(n,z),q=dot(n,d),J2=J.mul(J),sigma2=dot(d,d).mul(dot(z,z)).div(J2),r=p.mul(q).div(J),gamma=R(1).div(4).add(r.mul(3));
 assert(sigma2.mul(3).le(4));assert(r.mul(2).sub(1).mul(r.mul(2).sub(1)).le(sigma2));assert(R(1).div(56).le(gamma));assert(gamma.le(R(7).div(2)));
 const dp=sub(d,scale(n,q)),Dn=scale(dp,R(1).div(rho)),F=[int(),int(),int()],G=[int(),int(),int()];
 const Dq=dot(Dn,d).add(dot(n,F)),Dp=dot(Dn,z).add(dot(n,G)),DJ=dot(F,z).add(dot(d,G));
 const Dgamma=Dp.mul(q).add(p.mul(Dq)).sub(p.mul(q).mul(DJ.div(J))).mul(3).div(J);
 const DnGamma=dot(Dn,z).mul(q).add(p.mul(dot(Dn,d))).mul(3).div(J);
 const DvGamma=dot(n,G).mul(q).add(p.mul(dot(n,F))).sub(p.mul(q).mul(DJ.div(J))).mul(3).div(J);
 eq(Dgamma,DnGamma.add(DvGamma));
 const rho3=rho.mul(rho).mul(rho),B=J.mul(gamma),S=B.div(rho3),I=J.div(rho3),b=q.neg().div(rho),DI=DJ.div(rho3).add(I.mul(b.mul(3))),DS=DI.mul(gamma).add(I.mul(Dgamma));
 eq(DS,DJ.mul(R(1).div(4)).add(Dp.mul(q).add(p.mul(Dq)).mul(3)).div(rho3).add(S.mul(b.mul(3))));
}
console.log("512 exact bounded angular reweighting, full orientation split and material telescope checks passed");