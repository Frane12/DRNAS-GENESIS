// Exact rational regression for raw pressure event derivative/conditioning.
// Full NS tangent and certified error bounds are analytic in the companion note;
// this test independently checks their algebra, not PDE existence.
class Q {
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=(a,b)=>b?g(b,a%b):(a<0n?-a:a),v=g(n,d);this.n=n/v;this.d=d/v}
 add(b){b=toQ(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
 sub(b){b=toQ(b);return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
 mul(b){b=toQ(b);return new Q(this.n*b.n,this.d*b.d)}
 div(b){b=toQ(b);return new Q(this.n*b.d,this.d*b.n)}
 neg(){return new Q(-this.n,this.d)}
 abs(){return this.n<0n?this.neg():this}
 eq(b){b=toQ(b);return this.n===b.n&&this.d===b.d}
 le(b){b=toQ(b);return this.n*b.d<=b.n*this.d}
}
const toQ=x=>x instanceof Q?x:new Q(x);
const q=(n,d=1)=>new Q(n,d);
const a=(x,y)=>x.add(y),s=(x,y)=>x.sub(y),m=(x,y)=>x.mul(y);
const Vadd=(x,y)=>x.map((u,i)=>a(u,y[i])), Vsub=(x,y)=>x.map((u,i)=>s(u,y[i])), Vmul=(x,k)=>x.map(v=>m(v,k)), dot=(x,y)=>x.map((v,i)=>m(v,y[i])).reduce(a,q(0));
const lin=(n,v)=>Vadd(Vmul(v,q(1,4)),Vmul(n,dot(n,v).mul(3)));
const dlin=(n,dn,v)=>Vmul(Vadd(Vmul(dn,dot(n,v)),Vmul(n,dot(dn,v))),q(3));
const m0=(r,W)=>r.mul(r).div(r.add(W));
const m1=(r,W)=>q(1).sub(W.mul(W).div(r.add(W).mul(r.add(W))));
const m2=(r,W)=>q(2).mul(W).mul(W).div(r.add(W).mul(r.add(W)).mul(r.add(W)));
const hh=(u,r,W)=>Vmul(u,m0(r,W));
const dh=(u,r,W,v)=>Vadd(Vmul(v,m0(r,W)),Vmul(u,m1(r,W).mul(dot(u,v).div(r))));
function d2h(u,r,W,v,z){
 let qv=dot(u,v).div(r),qz=dot(u,z).div(r),mixed=dot(v,z).sub(qv.mul(qz)).div(r),d1=m1(r,W),d2=m2(r,W);
 return Vadd(Vadd(Vmul(z,d1.mul(qv)),Vmul(v,d1.mul(qz))),Vmul(u,d2.mul(qv).mul(qz).add(d1.mul(mixed))));
}
class Dual {
 constructor(v,d=q(0)){this.v=toQ(v);this.d=toQ(d)}
 add(b){b=dd(b);return new Dual(this.v.add(b.v),this.d.add(b.d))}
 sub(b){b=dd(b);return new Dual(this.v.sub(b.v),this.d.sub(b.d))}
 mul(b){b=dd(b);return new Dual(this.v.mul(b.v),this.d.mul(b.v).add(this.v.mul(b.d)))}
 div(b){b=dd(b);return new Dual(this.v.div(b.v),this.d.mul(b.v).sub(this.v.mul(b.d)).div(b.v.mul(b.v)))}
}
const dd=x=>x instanceof Dual?x:new Dual(x);
const dv=(v,d)=>v.map((x,i)=>new Dual(x,d[i]));
function dualdot(x,y){return x.map((v,i)=>v.mul(y[i])).reduce((v,z)=>v.add(z),dd(0))}
const dualscale=(x,k)=>x.map(v=>v.mul(k)), dualadd=(x,y)=>x.map((v,i)=>v.add(y[i])), dualsub=(x,y)=>x.map((v,i)=>v.sub(y[i]));
function dualh(u,r,W){const rr=r.mul(r).div(r.add(dd(W)));return dualscale(u,rr)}
function dualdh(u,r,W,v){const rr=r.mul(r).div(r.add(dd(W))),p=dd(1).sub(dd(W).mul(dd(W)).div(r.add(dd(W)).mul(r.add(dd(W)))));return dualadd(dualscale(v,rr),dualscale(u,p.mul(dualdot(u,v).div(r))))}
function duallin(n,x){return dualadd(dualscale(x,dd(q(1,4))),dualscale(n,dualdot(n,x).mul(dd(3))))}
let seed=20261225n;const rn=(n=31)=>{seed=(1103515245n*seed+12345n)%2147483648n;return Number(seed%BigInt(n))};
const rand=()=>q(rn(31)-15,1+rn(9)),vec=()=>[rand(),rand(),rand()];
const dirs=[[3,4,0,5],[0,5,12,13],[8,0,15,17],[1,2,2,3],[2,-3,6,7],[-4,3,0,5]];
const vel=()=>{let p=dirs[rn(dirs.length)],scale=q(1+rn(11),1+rn(7));return [p.slice(0,3).map(x=>scale.mul(x)),scale.mul(p[3])]};
const check=(x,msg)=>{if(!x)throw Error(msg)};
let nDerivative=0,nAxial=0,nSecant=0,nRoot=0;
for(let i=0;i<512;i++){
 let [U,rU]=vel(),[V,rV]=vel(),p=dirs[rn(dirs.length)],n=p.slice(0,3).map(x=>q(x,p[3])),w=vec(),rho=q(1+rn(9),1+rn(4)),dn=Vmul(Vsub(w,Vmul(n,dot(n,w))),q(1).div(rho));
 check(dot(n,n).eq(1)&&dot(n,dn).eq(0),'unit/tangent');
 let dU=vec(),dV=vec(),aU=vec(),aV=vec(),daU=vec(),daV=vec(),W=q(1+rn(11),1+rn(7));
 let d=Vsub(U,V),e=Vsub(hh(U,rU,W),hh(V,rV,W)),F=Vsub(aU,aV),A=Vsub(dh(U,rU,W,aU),dh(V,rV,W,aV));
 let dD=Vsub(dU,dV),de=Vsub(dh(U,rU,W,dU),dh(V,rV,W,dV)),dF=Vsub(daU,daV);
 let dA=Vsub(Vadd(d2h(U,rU,W,dU,aU),dh(U,rU,W,daU)),Vadd(d2h(V,rV,W,dV,aV),dh(V,rV,W,daV)));
 let f=dot(A,lin(n,d)).add(dot(e,lin(n,F)));
 let ft=dot(dA,lin(n,d)).add(dot(A,dlin(n,dn,d))).add(dot(A,lin(n,dD))).add(dot(de,lin(n,F))).add(dot(e,dlin(n,dn,F))).add(dot(e,lin(n,dF)));
 let UU=dv(U,dU),VV=dv(V,dV),rUU=new Dual(rU,dot(U,dU).div(rU)),rVV=new Dual(rV,dot(V,dV).div(rV)),aaU=dv(aU,daU),aaV=dv(aV,daV),nn=dv(n,dn);
 let ee=dualsub(dualh(UU,rUU,W),dualh(VV,rVV,W)),DD=dualsub(UU,VV),FF=dualsub(aaU,aaV),AA=dualsub(dualdh(UU,rUU,W,aaU),dualdh(VV,rVV,W,aaV));
 let fdual=dualdot(AA,duallin(nn,DD)).add(dualdot(ee,duallin(nn,FF)));
 check(f.eq(fdual.v)&&ft.eq(fdual.d),'full six term deriv');nDerivative++;
 // Symmetry of D²h as an independent algebra check.
 check(d2h(U,rU,W,dU,aU).every((x,j)=>x.eq(d2h(U,rU,W,aU,dU)[j])),'D²h symmetry');nDerivative++;
}
for(let i=0;i<128;i++){
 let U=q(1+rn(25),1+rn(5)),V=q(1+rn(25),1+rn(5)),W=q(1+rn(9),1+rn(3)),aU=rand(),aV=rand(),e1=[q(1),q(0),q(0)],v=x=>[x,q(0),q(0)];
 let e=Vsub(hh(v(U),U,W),hh(v(V),V,W)),F=v(aU.sub(aV)),A=Vsub(dh(v(U),U,W,v(aU)),dh(v(V),V,W,v(aV))),d=v(U.sub(V));
 let hs=x=>x.mul(x).mul(x).div(x.add(W)),hp=x=>q(2).mul(x).sub(W).add(W.mul(W).mul(W).div(x.add(W).mul(x.add(W))));
 let scalar=q(13,4).mul(hp(U).mul(aU).sub(hp(V).mul(aV)).mul(U.sub(V)).add(hs(U).sub(hs(V)).mul(aU.sub(aV))));
 check(scalar.eq(dot(A,lin(e1,d)).add(dot(e,lin(e1,F)))),'axial scalar reduction');nAxial++;
}
for(let i=0;i<512;i++){
 let A=rand(),B=rand(),C=rand(),h=q(1+rn(10),1+rn(9)),d=q(1+rn(10),1+rn(9)),f=t=>A.add(B.mul(t)).add(C.mul(t).mul(t));
 let e0=rand(),eMinus=rand(),f0=f(q(0)),fm=f(d.neg()),f0t=f0.add(e0),fmt=fm.add(eMinus),sec=f0t.sub(fmt).div(d),L=f0t.add(sec.mul(h)),M=C.abs().mul(2);
 let bound=M.mul(h).mul(h.add(d)).div(2).add(e0.abs().mul(q(1).add(h.div(d)))).add(eMinus.abs().mul(h.div(d)));
 check(f(h).sub(L).abs().le(bound),'secant error');
 let trueSec=f0.sub(fm).div(d),fp=B.add(C.mul(2).mul(h));
 check(fp.sub(trueSec).abs().eq(M.mul(h.add(d.div(2)))),'quadratic sharp slope error');nSecant+=2;
}
for(let i=0;i<128;i++){
 let slope=q(-(1+rn(31)),1+rn(9)),T0=rand(),c=rand(),parameter=rand(),T=T0.add(c.mul(parameter));
 let f=(t,l)=>slope.mul(t.sub(T0).sub(c.mul(l))),dt=slope,dparam=slope.mul(c).neg();
 check(f(T,parameter).eq(0)&&dparam.neg().div(dt).eq(c),'event sensitivity');nRoot++;
}
console.log(JSON.stringify({full_product_and_symmetry_checks:nDerivative,axial_reduction_checks:nAxial,secant_bound_checks:nSecant,simple_root_checks:nRoot,total:nDerivative+nAxial+nSecant+nRoot},null,2));
