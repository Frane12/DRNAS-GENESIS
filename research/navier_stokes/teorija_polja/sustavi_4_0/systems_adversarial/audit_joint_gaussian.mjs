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
