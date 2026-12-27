// Full signed Fourier proof regression: material anchor vs Eulerian pressure jets (order 3).
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}}
const f=(n,d=1)=>new F(n,d),zero=f(0),one=f(1);
class C{constructor(r=zero,i=zero){this.r=r;this.i=i}add(b){return new C(this.r.add(b.r),this.i.add(b.i))}sub(b){return new C(this.r.sub(b.r),this.i.sub(b.i))}mul(b){return new C(this.r.mul(b.r).sub(this.i.mul(b.i)),this.r.mul(b.i).add(this.i.mul(b.r)))}s(a){return new C(this.r.mul(a),this.i.mul(a))}conj(){return new C(this.r,zero.sub(this.i))}I(){return new C(zero.sub(this.i),this.r)}eq(b){return this.r.eq(b.r)&&this.i.eq(b.i)}}
const Z=new C(),cv=(r,i=0)=>new C(f(r),f(i)),zv=()=>[Z,Z,Z],vadd=(a,b)=>a.map((x,i)=>x.add(b[i])),vsub=(a,b)=>a.map((x,i)=>x.sub(b[i])),vs=(a,s)=>a.map(x=>x.s(s)),vc=(a,s)=>a.map(x=>x.mul(s)),dotK=(k,a)=>a.reduce((s,x,i)=>s.add(x.s(f(k[i]))),Z),dot=(a,b)=>a.reduce((s,x,i)=>s.add(x.mul(b[i])),Z),nonzero=a=>a.some(x=>!x.eq(Z));
const key=k=>k.join(','),unkey=k=>k.split(',').map(Number),plus=(a,b)=>a.map((x,i)=>x+b[i]),norm=k=>k.reduce((s,x)=>s+x*x,0);
function put(m,k,v){let x=key(k),n=vadd(m.get(x)||zv(),v);if(nonzero(n))m.set(x,n);else m.delete(x)}
function add(...maps){let m=new Map();for(let x of maps)for(let [k,v] of x)put(m,unkey(k),v);return m}
function scale(m,s){return new Map([...m].map(([k,v])=>[k,vs(v,s)]))}
function proj(k,v){let n=norm(k);if(!n)return v;let d=dotK(k,v);return vsub(v,k.map(x=>d.s(f(x,n))))}
function adv(a,b){let m=new Map();for(let [k,x] of a)for(let [l,y] of b){let K=plus(unkey(k),unkey(l)),c=dotK(unkey(l),x).I().s(f(-1));if(!c.eq(Z))put(m,K,vc(y,c))}return new Map([...m].map(([k,v])=>[k,proj(unkey(k),v)]).filter(([k,v])=>nonzero(v)))}
function pacc(a,b){let m=new Map();for(let [k,x] of a)for(let [l,y] of b){let K=plus(unkey(k),unkey(l)),n=norm(K);if(!n)continue;let c=dotK(K,x).mul(dotK(K,y)).I().s(f(1,n));if(!c.eq(Z))put(m,K,K.map(j=>c.s(f(j))))}return m}
function vis(m,nu){return new Map([...m].map(([k,v])=>[k,vs(v,nu.mul(f(-norm(unkey(k)))))]).filter(([k,v])=>nonzero(v)))}
const at=m=>[...m.values()].reduce(vadd,zv()),anchor=m=>{let a=new Map(m);put(a,[0,0,0],vs(at(m),f(-1)));return a};
const dir=(m,v)=>new Map([...m].map(([k,a])=>[k,vc(a,dotK(unkey(k),v).I())]).filter(([k,a])=>nonzero(a)));
function jets(u,nu,A){let a0=A(u),a1=A(add(adv(a0,a0),vis(a0,nu))),a2=A(add(adv(a1,a0),adv(a0,a1),vis(a1,nu))),a3=A(add(adv(a2,a0),scale(adv(a1,a1),f(2)),adv(a0,a2),vis(a2,nu)));return [a0,a1,a2,a3]}
function pjets([u,v,w,z]){return [pacc(u,u),scale(pacc(u,v),f(2)),scale(add(pacc(u,w),pacc(v,v)),f(2)),scale(add(pacc(u,z),scale(pacc(v,w),f(3))),f(2))]}
let checks=0;function check(x){if(!x)throw Error('failed');checks++}
function veq(a,b){return a.every((x,i)=>x.eq(b[i]))}
for(let n=0;n<3;n++){
 let u=new Map();let modes=[[[1,0,0],[Z,cv(1,n),cv(n,1)]],[[0,1,0],[cv(n+1,1),Z,cv(1,-n)]],[[0,0,1],[cv(n,1),cv(1,1),Z]]];if(n===2)modes.push([[1,1,0],[cv(1,1),cv(-1,-1),cv(0,1)]]);
 for(let [k,v] of modes){put(u,k,v);put(u,k.map(x=>-x),v.map(x=>x.conj()))}
 if(n===1)put(u,[0,0,0],[cv(2),cv(-1),cv(1)]);
 let nu=f(1,100),us=jets(u,nu,x=>x),ws=jets(u,nu,anchor),ps=pjets(us),qs=pjets(ws),U=at(us[0]),acc=at(add(us[1],dir(us[0],U))),j=at(add(us[2],scale(dir(us[1],U),f(2)),dir(dir(us[0],U),U),dir(us[0],acc)));
 let [p,p1,p2,p3]=ps;
 let material=[at(p),at(add(p1,dir(p,U))),at(add(p2,scale(dir(p1,U),f(2)),dir(dir(p,U),U),dir(p,acc))),at(add(p3,scale(dir(p2,U),f(3)),scale(dir(dir(p1,U),U),f(3)),dir(dir(dir(p,U),U),U),scale(dir(p1,acc),f(3)),scale(dir(dir(p,U),acc),f(3)),dir(p,j)))];
 for(let i=0;i<4;i++){check(veq(material[i],at(qs[i])));check(veq(at(ws[i]),zv()));for(let [k,v] of ws[i])check(dotK(unkey(k),v).eq(Z))}
 // Direct constant-shift invariance of pressure acceleration field, not just evaluation.
 let a0=qs[0],b0=ps[0];for(let K of new Set([...a0.keys(),...b0.keys()]))check(veq(a0.get(K)||zv(),b0.get(K)||zv()));
}

console.log(checks+' exact checks passed');
