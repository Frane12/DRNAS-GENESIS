// Exact signed time-Fourier Kronecker packing, no missing generated residual modes.
const abs=x=>x<0n?-x:x,key=a=>a.join(','),unkey=s=>s.split(',').map(Number);
function put(m,k,v){let x=key(k),n=(m.get(x)||0n)+v;if(n)m.set(x,n);else m.delete(x)}
function direct(A,B){let C=new Map();for(let [x,a] of A)for(let [y,b] of B){let m=unkey(x).map((v,i)=>v+unkey(y)[i]);put(C,m,a*b)}return C}
function conv(A,B,p,q,Ka,Kb){let S=2*(Ka+Kb)+1,L=S**3,N=(p+q+1)*L;
let a1=[...A.values()].reduce((s,x)=>s+abs(x),0n),b1=[...B.values()].reduce((s,x)=>s+abs(x),0n),am=[...A.values()].reduce((m,x)=>abs(x)>m?abs(x):m,0n),bm=[...B.values()].reduce((m,x)=>abs(x)>m?abs(x):m,0n);
let M=a1*bm<b1*am?a1*bm:b1*am;
let w=Math.max(8,Math.ceil((2n*M+1n).toString(2).length/8)*8),base=1n<<BigInt(w),mask=base-1n;if(!(base>2n*M))throw Error('digit bound');
function pack(A,K,P){let R=0n;for(let [k,x] of A){let [t,i,j,z]=unkey(k);if(t<0||t>P||[i,j,z].some(v=>Math.abs(v)>K))throw Error('support');let index=t*L+(i+K)+S*(j+K)+S*S*(z+K);R+=x<<BigInt(w*index)}return R}
let R=pack(A,Ka,p)*pack(B,Kb,q),C=new Map();for(let i=0;i<N;i++){let d=R&mask;if(d>=base/2n)d-=base;R=(R-d)>>BigInt(w);if(abs(d)>M)throw Error('digit bound failed');if(d){let t=Math.floor(i/L),a=i%L,x=a%S,y=Math.floor(a/S)%S,z=Math.floor(a/(S*S)),K=Ka+Kb;put(C,[t,x-K,y-K,z-K],d)}}if(R!==0n)throw Error('unremoved high output');return C}
function equal(A,B){return A.size===B.size&&[...A].every(([k,v])=>B.get(k)===v)}
let seed=1234567n;function rng(m){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(m))}
let count=0;function check(x){if(!x)throw Error('failure');count++}
for(let t=0;t<128;t++){let p=1+rng(4),q=1+rng(4),Ka=1+rng(3),Kb=1+rng(3),A=new Map(),B=new Map();for(let i=0;i<20;i++){put(A,[rng(p+1),rng(2*Ka+1)-Ka,rng(2*Ka+1)-Ka,rng(2*Ka+1)-Ka],BigInt(rng(2001)-1000));put(B,[rng(q+1),rng(2*Kb+1)-Kb,rng(2*Kb+1)-Kb,rng(2*Kb+1)-Kb],BigInt(rng(2001)-1000));}
let C=conv(A,B,p,q,Ka,Kb),D=direct(A,B);check(equal(C,D));
for(let [k,v] of C){let a=unkey(k);check(a[0]>=0&&a[0]<=p+q&&a.slice(1).every(x=>Math.abs(x)<=Ka+Kb))}
}

console.log(count+' exact checks passed');
