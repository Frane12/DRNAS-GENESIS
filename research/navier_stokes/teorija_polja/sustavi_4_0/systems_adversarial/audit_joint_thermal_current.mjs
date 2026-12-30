// Exact Gaussian moment audit; no numerical quadrature.
// polynomials in x,y,z with BigInt coefficients
const key=a=>a.join(",");
const get=k=>k.split(",").map(Number);
const mon=(c,a=[0,0,0])=>new Map([[key(a),BigInt(c)]]);
const add=(...ps)=>{const r=new Map();for(const p of ps)for(const[k,c]of p)r.set(k,(r.get(k)||0n)+c);return new Map([...r].filter(([k,c])=>c!==0n));};
const scale=(p,c)=>new Map([...p].map(([k,a])=>[k,a*BigInt(c)]));
const mul=(p,q)=>{let r=new Map();for(const[k,a]of p)for(const[l,b]of q){const i=get(k),j=get(l),m=key(i.map((v,k)=>v+j[k]));r.set(m,(r.get(m)||0n)+a*b)}return new Map([...r].filter(([k,c])=>c!==0n));};
const diff=(p,j)=>{let r=new Map();for(const[k,c]of p){let a=get(k);if(a[j]){const n=a[j]--;r.set(key(a),c*BigInt(n));}}return r;};
const axes=[mon(1,[1,0,0]),mon(1,[0,1,0]),mon(1,[0,0,1])];
const [x,y,z]=axes, one=mon(1), square=p=>mul(p,p);
const r2=add(square(x),square(y)), z2=square(z);
const v=[mul(x,add(z2,mon(-1))),mul(y,add(z2,mon(-1))),mul(z,add(mon(2),scale(r2,-1)))];
// d_i(p G) = (d_i p - x_i p) G
const D=(p,j)=>add(diff(p,j),scale(mul(axes[j],p),-1));
const div=add(...v.map((p,j)=>D(p,j)));
if(div.size)throw Error("divergence nonzero");
const grad=v.map(p=>axes.map((_,j)=>D(p,j)));
const lap=v.map(p=>add(...axes.map((_,j)=>D(D(p,j),j))));
const omega=[add(grad[2][1],scale(grad[1][2],-1)),add(grad[0][2],scale(grad[2][0],-1)),add(grad[1][0],scale(grad[0][1],-1))];
const wzFactor=mul(z,add(mon(7),scale(add(r2,z2),-1)));
const assertZero=p=>{if(p.size)throw Error("polynomial mismatch")};
assertZero(add(omega[0],mul(y,wzFactor)));assertZero(add(omega[1],scale(mul(x,wzFactor),-1)));assertZero(omega[2]);
const S=add(...omega.flatMap((p,i)=>omega.map((q,j)=>mul(mul(p,q),grad[i][j]))));
const P=add(...v.flatMap((p,i)=>v.flatMap((q,j)=>v.map((_,k)=>scale(mul(mul(grad[i][k],grad[j][k]),grad[i][j]),-1)))));


const df=n=>{let p=1n;for(let i=n-1;i>0;i-=2)p*=BigInt(i);return p;};
const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let c=a%b;a=b;b=c}return a};
const moment=(p,d)=>{
 let terms=[...p].map(([k,c])=>[get(k),c]).filter(([a])=>a.every(n=>n%2===0));
 const max=Math.max(0,...terms.map(([a])=>a.reduce((s,n)=>s+n/2,0)));
 const den=BigInt(d)**BigInt(max);
 let num=0n;for(const[a,c]of terms){const order=a.reduce((s,n)=>s+n/2,0);num+=c*a.reduce((r,n)=>r*df(n),1n)*BigInt(d)**BigInt(max-order);}
 const g=gcd(num,den);return [num/g,den/g];
};
const U=moment(add(...v.map(square)),2);
const Z=moment(add(...grad.flat().map(square)),2);
const W=moment(add(...omega.map(square)),2);
const A=moment(add(...lap.map(square)),2);
const stretch=moment(S,3), convective=moment(P,3);
const want=(a,b,n,d)=>{if(a!==BigInt(n)||b!==BigInt(d))throw Error("moment mismatch")};
want(...U,7,4);want(...Z,63,8);want(...W,63,8);want(...A,693,16);want(...stretch,-32,27);want(...convective,-32,27);
// a/nu=100: 100*(32/27)*(2/3)^(3/2)>693/16, compare positive squares exactly.
if(100n**2n*32n**2n*8n*16n**2n<=693n**2n*27n**3n)throw Error("growth threshold");
const results={U:U.join("/"),Z:Z.join("/"),omega:W.join("/"),A:A.join("/"),S_after_gaussian_mass:stretch.join("/"),P_after_gaussian_mass:convective.join("/"),growth_at_a_over_nu_100:true};
console.log(JSON.stringify(results));

// Fourier transforms in the unitary convention. For each odd polynomial p,
// FT[p exp(-beta |x|²/2)] = i beta^(-3/2) F exp(-|k|²/(2 beta))/den.
const ftOdd=(p,beta)=>{
 const max=Math.max(...[...p.keys()].map(k=>get(k).reduce((a,b)=>a+b,0)));
 let out=new Map();
 for(const[k,c]of p){
  const a=get(k),n=a.reduce((s,x)=>s+x,0);
  if(n%2!==1)throw Error('even monomial in odd transform');
  let q=one;for(let j=0;j<3;j++)for(let d=0;d<a[j];d++)q=add(scale(diff(q,j),beta),scale(mul(axes[j],q),-1));
  out=add(out,scale(q,c*(n%4===1?1n:-1n)*BigInt(beta)**BigInt(max-n)));
 }
 return {p:out,den:BigInt(beta)**BigInt(max)};
};
const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const plus=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
const radial=(p,h,an,ad)=>{
 let out=[0n,1n];
 for(const[k,c]of p){
  const ex=get(k);if(ex.some(n=>n%2))continue;
  const m=ex.reduce((s,v)=>s+v/2,0);
  let num=c*ex.reduce((p,n)=>p*df(n),1n),den=df(2*m+2);
  // sphere average denominator (2m+1)!!; df(2m+2) has exactly this value
  for(let j=0;j<m;j++){num*=BigInt(3+h+2*j)*BigInt(ad);den*=2n*BigInt(an)}
  out=plus(out,rat(num,den));
 }
 return out;
};
const fv=v.map(p=>ftOdd(p,1));
const raw=v.map((_,i)=>add(...v.map((p,j)=>mul(p,grad[i][j]))));
const fg=raw.map(p=>ftOdd(p,2));
const vv=add(...fv.map(x=>square(x.p)));
let cross=new Map();const common=fg.reduce((p,x)=>p*x.den,1n);
for(let i=0;i<3;i++)cross=add(cross,scale(mul(fv[i].p,fg[i].p),-common/fg[i].den));
// Even weighted moments first cross-check original Cartesian U,Z,A and cubic P.
want(...radial(vv,0,1,1),7,4);
want(...times(radial(vv,2,1,1),rat(3n,2n)),63,8);
want(...times(radial(vv,4,1,1),rat(15n,4n)),693,16);
// cross, alpha=3/4, h=2: base Gaussian mass times 3/(2 alpha)=2.
// beta^-3/2*alpha^-3/2=(2/3)^(3/2).
want(...times(radial(cross,2,3,4),rat(2n,common)),-32,27);
// h=1,3 with alpha=1; base=2 pi and 4 pi respectively
const Cpi=times(radial(vv,1,1,1),rat(2n));
const Dpi=times(radial(vv,3,1,1),rat(4n));
// h=1 cross alpha=3/4, base=2 pi*(4/3)^2, beta^-3/2=1/(2 sqrt(2)).
// Hence P_C / (pi/sqrt(2)) = (16/9)*radial(cross,1)/common.
const PCpi=times(radial(cross,1,3,4),rat(16n,9n*common));
console.log(JSON.stringify({C_over_pi:Cpi.join('/'),D_over_pi:Dpi.join('/'),PC_over_pi_over_sqrt2:PCpi.join('/'),crosscheck:'U,Z,A,P exact'}));

// a=200 nu: strict positive derivatives of Q=UZ and C.
if(200n**2n*32n**2n*8n*16n<=315n**2n*27n**3n)throw Error('Q growth');
if(200n**2n*2944n**2n<=2n*32n**2n*8505n**2n)throw Error('C growth');
// Q_c=27 pi^4 nu^4; C_c=2 pi^2 nu^2. Use pi<4.
if(200n**4n*441n<=32n*27n*4n||200n**2n*32n<=5n*2n*4n)throw Error('outside both');
console.log(JSON.stringify({Q_growth_at_200:true,C_growth_at_200:true,outside_both_at_200:true}));

// exact radial coefficients of M_j(v) and P_j(v)
const Rbase=(h,an,ad)=>{
 let v=rat(1n);
 if(h%2===0){for(let j=0;j<h/2;j++)v=times(v,rat(BigInt(3+2*j)*BigInt(ad),2n*BigInt(an)));}
 else {v=rat(2n*BigInt(ad)**BigInt((3+h)/2),BigInt(an)**BigInt((3+h)/2));for(let j=1;j<=(h-1)/2;j++)v=times(v,rat(BigInt(j+1)));}
 return v;
};
const Ms=Array.from({length:7},(_,h)=>times(radial(vv,h,1,1),Rbase(h,1,1)));
const Ps=Array.from({length:5},(_,h)=>times(times(radial(cross,h,3,4),Rbase(h,3,4)),rat(1n,common)));
const num=x=>Number(x[0])/Number(x[1]);
const Mv=Ms.map((r,h)=>num(r)*(h%2?Math.PI:Math.PI**1.5));
const Pv=Ps.map((r,h)=>num(r)*(h%2?Math.PI/2**1.5:Math.PI**1.5*(2/3)**1.5));
const m=Mv.map(x=>x/Mv[0]);
const evaluate=Amp=>{
 const p=Array.from({length:5},(_,h)=>2*(-Amp*Pv[h]/Mv[0]-m[h+2]+m[2]*m[h]));
 const g=(i,j)=>m[i+j]-m[i]*m[j],gd=(i,j)=>p[i+j]-p[i]*m[j]-m[i]*p[j];
 const rho=g(1,2)/Math.sqrt(g(1,1)*g(2,2));
 const rhod=(gd(1,2)-g(1,2)*.5*(gd(1,1)/g(1,1)+gd(2,2)/g(2,2)))/Math.sqrt(g(1,1)*g(2,2));
 return {Amp,rho,rhod,gd:[gd(1,1),gd(1,2),gd(2,2)]}
}
console.log(JSON.stringify({Mcoeff:Ms.map(x=>x.join('/')),Pcoeff:Ps.map(x=>x.join('/')),M:Mv,P:Pv,eval:[evaluate(200),evaluate(-200),evaluate(0)]}));

// Exact interval sign of covariance correlation derivative (Machin pi enclosure).
const neg=a=>[-a[0],a[1]];
const cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
const ri=x=>[x,x], imin=xs=>xs.reduce((a,b)=>cmp(a,b)<=0?a:b),imax=xs=>xs.reduce((a,b)=>cmp(a,b)>=0?a:b);
const ia=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])], ineg=a=>[neg(a[1]),neg(a[0])], isub=(a,b)=>ia(a,ineg(b));
const im=(a,b)=>{const x=a.flatMap(v=>b.map(w=>times(v,w)));return [imin(x),imax(x)]};
const id=(a,b)=>{if(cmp(b[0],rat(0n))<=0&&cmp(b[1],rat(0n))>=0)throw Error('division interval contains zero');return im(a,[rat(b[1][1],b[1][0]),rat(b[0][1],b[0][0])]);};
const itan=q=>{let s=rat(0n);for(let k=0;k<24;k++)s=plus(s,rat(k%2?-1n:1n,BigInt(2*k+1)*q**BigInt(2*k+1)));const next=rat(1n,49n*q**49n);return [s,plus(s,next)]};
const ipi=isub(im(ri(rat(16n)),itan(5n)),im(ri(rat(4n)),itan(239n)));
const rootFloor=n=>{if(n<0n)throw Error('sqrt negative');let lo=0n,hi=1n;while(hi*hi<=n)hi*=2n;while(hi-lo>1n){const m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return lo};
const isqrt=a=>{const sc=10n**25n;const l=rootFloor(a[0][0]*sc*sc/a[0][1]),h=rootFloor(a[1][0]*sc*sc/a[1][1]);return [rat(l,sc),rat(h+1n,sc)]};
const sqpi=isqrt(ipi), sq2=isqrt(ri(rat(2n))),sq23=isqrt(ri(rat(2n,3n)));
const imom=Ms.map((r,h)=>{const b=id(ri(r),ri(Ms[0]));return h%2?id(b,sqpi):b});
const iprod=Ps.map((r,h)=>{const b=id(ri(r),ri(Ms[0]));return h%2?id(b,im(ri(rat(2n)),im(sq2,sqpi))):im(b,im(ri(rat(2n,3n)),sq23));});
const diffRho=(amp,visc)=>{
 const d=Array.from({length:5},(_,h)=>im(ri(rat(2n)),ia(im(ri(rat(-BigInt(amp))),iprod[h]),im(ri(rat(BigInt(visc))),isub(im(imom[2],imom[h]),imom[h+2])))));
 const g=(i,j)=>isub(imom[i+j],im(imom[i],imom[j]));
 const gd=(i,j)=>isub(isub(d[i+j],im(d[i],imom[j])),im(imom[i],d[j]));
 const N=isub(gd(1,2),im(im(ri(rat(1n,2n)),g(1,2)),ia(id(gd(1,1),g(1,1)),id(gd(2,2),g(2,2)))));
 return id(N,isqrt(im(g(1,1),g(2,2))));
};
const minus=diffRho(200,1),plusrho=diffRho(-200,1);
if(cmp(minus[1],rat(0n))>=0||cmp(plusrho[0],rat(0n))<=0)throw Error('rho sign not certified');
// exact rational decimal enclosures; verify rounded range rather than using floating projection.
if(cmp(minus[0],rat(-1463259n,1000000n))<0||cmp(minus[1],rat(-1463257n,1000000n))>0)throw Error('rho numerical bracket');
if(cmp(plusrho[0],rat(1463257n,1000000n))<0||cmp(plusrho[1],rat(1463259n,1000000n))>0)throw Error('rho positive bracket');
console.log(JSON.stringify({rho_dot_over_nu_at_negative_200:[-1.463259,-1.463257],rho_dot_at_sign_twin:[1.463257,1.463259],rational_interval_certification:true}));

// Exact local B2=2M−2S Lu, both raw convective and B2 fields have Gaussian beta=2.
const Mpol=v.map((_,i)=>add(...v.flatMap((_,j)=>v.map((_,k)=>mul(grad[j][k],D(grad[i][k],j))))));
const Bpol=v.map((_,i)=>add(scale(Mpol[i],2),...v.map((_,j)=>mul(add(grad[i][j],grad[j][i]),lap[j]))));
const fb=Bpol.map(p=>ftOdd(p,2));
const commonR=fg.reduce((p,x)=>p*x.den,1n), commonB=fb.reduce((p,x)=>p*x.den,1n);
const rr=fg.map(x=>scale(x.p,commonR/x.den)),bb=fb.map(x=>scale(x.p,commonB/x.den));
const dotRB=add(...rr.map((p,i)=>mul(p,bb[i])));
const kR=add(...rr.map((p,i)=>mul(p,axes[i]))),kB=add(...bb.map((p,i)=>mul(p,axes[i])));
const mixedProjection=times(plus(radial(dotRB,0,1,2),neg(radial(mul(kR,kB),-2,1,2))),rat(-1n,commonR*commonB));
const LuM=moment(add(...lap.map((p,i)=>scale(mul(p,Mpol[i]),-1))),3);
console.log(JSON.stringify({N_B2_over_pi3half_over_2sqrt2:mixedProjection.join('/'),LuM_over_cubicGaussianMass:LuM.join('/')}));

// Pure product modified current at u0=-200 nu v_G:
// F0' = a^4 pi^3 [ a^2*(7/4)*48939/(14336*2sqrt2)
// +2nu*a*(7/4)*(128/27)*(2/3)^1.5
// -nu^2*(2*(7/4)*(9009/32)+4*(63/8)*(693/16)) ].
// Drop the strictly positive mixed term and use sqrt2<2.
const lowerQuartic=times(rat(200n**2n*48939n,14336n*4n),rat(7n,4n));
const cost=plus(times(rat(2n*7n,4n),rat(9009n,32n)),times(rat(4n*63n,8n),rat(693n,16n)));
if(cmp(lowerQuartic,cost)<=0)throw Error('modified current must grow');
console.log(JSON.stringify({F0_dot_at_minus_200_positive:true,lowerQuartic:lowerQuartic.join('/'),cost:cost.join('/')}));