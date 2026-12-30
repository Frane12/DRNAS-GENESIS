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
