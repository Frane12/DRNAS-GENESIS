# Independent native P4 first100 high diagonal uncentered derivative audit

**DOKAZANO, periodic continuum and exact same initial data:** independent integer replay confirms the exact coefficient and all-mode residual inputs in 7d7bf347c6e3795fdec09c3b01945af4361b967d. The bound 144/625 < F2_H'(t)/t <1060 and 144/25 <F2_H(t)/t²<324 holds throughout 0<t≤1/100. At t=0 F2_H=F2_H'=0 exactly. No sign asserted for full F2, mixed, centered W, or alpha remainder, no R³ or future extension.

## Independently reproduced Fourier inputs

I implemented the polynomial recurrence separately in JS BigInt, from the archived initial datum and ν=1/1000, with common-denominator exact Leray projection and direct all-pairs convolution. All residual orders 0,1,2,3 vanish exactly. Nonzero mode counts for a_0..a_4: 20,92,308,684,1276; denominator bit lengths 5,16,44,78,124. Residual n=4..8 mode counts and norm ceilings exactly:

|n|modes|H3|H4|H5|
|--|--:|--:|--:|--:|
|4|2132|54972|249208|1179270|
|5|3092|88864|463753|2506724|
|6|4588|276556|1550348|9038234|
|7|6492|762579|4707746|30105254|
|8|8852|1767386|11794331|81634152|

The sums of these ceilings with factors h^(n−4), h=1/100, are respectively 5588907585286/10^8,25400539048931/10^8,120527198499552/10^8, strictly below 56000,255000,1210000.

Independently recomputed Wiener coefficient ceilings W_l(a_n), l=0..6:
[10,13,16,22,32,47,70]
[18,36,73,157,352,816,1949]
[61,146,374,1024,2948,8844,27487]
[190,563,1778,5920,20644,74964,282125]
[693,2414,8930,34775,141609,599928,2633051].
H3 ceilings [6,21,87,413,2100], high H3 [0,17,86,413,2100], H4 independently [8,46,242,1395,8309], H5 [11,105,712,4950,34424]. Initial component curl Wiener ceilings at denominator 16 were [0,104,104]. Thus all norm inputs from previous dependent archives were independently matched.

### Exact commutator and local existence check

On nonzero integer modes the binomial commutator bound after one differentiated advected factor gives
C_m(v)=Σ_{l=1}^m binom(m,l) W_l(v)+Σ_{l=0}^m binom(m,l)W_{l+1}(v).
At h its exact rational ceilings for m=3,4,5 are 28466788345/10^8,70666494993/10^8,177221572388/10^8. This independently verifies <285,<707,<1773. The homogeneous H3 Fourier estimate Σ|k||e_k|≤8||e||dotH3 follows from Σ_{k≠0}|k|^-4<64: integer max-coordinate radius shells have 24n²+2 modes and |k|≥n, so the sum ≤24(2)+2(4/3)<64 by integral comparisons. The self transport commutator has symbol factor m 2^(m−2) (m=3,4,5) via mean value and power sum, times two convolutions with one low derivative ℓ1 factor each. Thus its norm is bounded by 96 e3 e3, 256 e3 e4, 640 e3 e5 respectively. Leray is orthogonal and the principal advective pair cancels by solenoidality. On the solely low e3≤1/10 bootstrap total coefficients <300,<740,<1850. High error e4/e5 need not be small for this estimate.

On the locally smooth solution from initial finite Fourier data, regularized norm inequality gives e_m(t)≤R_m∫_0^t exp(C_m(t-s))s⁴ds. Endpoint integral factors at h are bounded by 24/5,5,4500 as in final archive: the last two rational comparisons use 24·4096/(37/5)^5<5, 24·402653184/(37/2)^5<4500. The elementary e²<8 and e<3 give the exponential bounds. This yields 268800t⁵,1275000t⁵,5445000000t⁵. e3(h)=2688/10^8<1/10 closes the bootstrap, e4(h)=1275/10^7<1/10, e5(h)=5445/10^4. The verified compact-prefix H3 bound on v+e allows ordinary strong continuation through h, so no presumption of existence up to a later time is needed.

For the actual time derivative, independently checked product bounds from |p+q|³≤4(|p|³+|q|³):
||v·∇e||H3≤224e3+44e4, ||e·∇v||H3≤472e3, ||e·∇e||H3≤32e3²+32e3e4. They use v3<7,v4<13,W0<11,W1<14 as above, and all modes. Hence ||e_t||H3≤710e3+44e4+νe5+56000t⁴; at h precisely 257993/10^7<26/1000. This includes the true viscosity and is not a finite-difference derivative.

### Independent phase replay and strict derivative

The exact cross-polynomial leading squared norms from independent complete bilinear Fourier convolution of (∇²curl P_H v/t) with curl v matched:
n0 437614704000000/589824000000;
n1 1708854294334659508974077390250000/55339272812888064000000000000;
n2 12624133852925201434644623441957336463965210153550000000/13027536040006336283018315956224000000000000000.
The high H3/W1 product ceiling convolution for n3..7 yields [64295,225354,746723,2179282,5069400]. Thus the full actual difference estimate and all rational comparisons in final archive are valid: ||H_H/t||<18, ||H_H'−H_H/t||<98/100, ||ω||∞<10, ||ω_t||∞<40, ||X||>25 (exact strict lower comparison exceeds 25 by 44123837724/10^12); a=137/256. B_h=H_H/t, Q_H=∫ B_hᵀ A_a B_h>625/(100+a)>144/25, Q_H<324.

For completeness relative orientation derivative follows directly using augmented unit n=(ω,√a)/√(|ω|²+a) and h=(h_vec,0), Q=hᵀ(I−nnᵀ)h. Since n_t⊥n, |h·n_t|≤√Q|n_t| and |h·n|≤(|ω|/√a)√Q. Also |n_t|≤|ω_t|/√(|ω|²+a). Therefore |hᵀ A_a,t h|≤2|ω_t|Q/√a, even at ω=0. Differentiate F2_H=t² Q_H, keep actual H_H' and actual ω_t. The lower bracket is exactly 2−2(.98)/(12/5)−2(.01)40(10/7)=17/420>1/25. Thus F2_H'/t>144/625 (in fact >204/875), and upper counterpart <1060. Equality of stock and derivative at t=0 follows from initial high receiver exactly zero. The same anchored inequality covers all positive times in all first100 slabs; not independent reinitializations.

## Reproduction code (independent JS integer kernel)

The following reproduces the full residual table; coordinates and real/imag Fourier components are BigInt, and no generated mode is cut. It uses no numerical arithmetic in the residual norm ceilings.
```js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},lcm=(a,b)=>a/gcd(a,b)*b;
const key=(x,y,z)=>[x,y,z].join(','),k3=k=>k.split(',').map(BigInt),k2=k=>k.reduce((a,x)=>a+x*x,0n);
const add=(m,k,v)=>{const a=m.get(k),w=a?v.map((x,i)=>x+a[i]):v;if(w.some(x=>x))m.set(k,w);else m.delete(k)};
function reduce(d,m){let g=d;for(const v of m.values()){for(const x of v)g=gcd(g,x);if(g===1n)break;}if(g>1n){d/=g;for(const [k,v] of m)m.set(k,v.map(x=>x/g));}return [d,m]}
function sum(ops){let d=1n;for(const [A,n,q] of ops)d=lcm(d,A[0]*q);let m=new Map();for(const [A,n,q] of ops){let f=n*(d/(A[0]*q));for(const [k,v] of A[1])add(m,k,v.map(x=>f*x));}return reduce(d,m)}
function init(){let m=new Map();for(let ax of [1,2])for(let n of [-1n,0n,1n])for(let s of [-1n,1n]){let k=[n,0n,0n];k[ax]=s;let v=n===0n?[16n,0n,0n,0n,0n,0n]:[-4n,4n*n,0n,0n,0n,0n];v[2*ax]=-n*s*v[0];v[2*ax+1]=-n*s*v[1];add(m,key(...k),v);}for(let n of [-1n,1n])for(let i of [-1n,1n])for(let j of [-1n,1n])add(m,key(n,i,j),[0n,2n*n,0n,-i,0n,-j]);return reduce(16n,m)}
function proj(A){let z=1n;for(const k of A[1].keys())z=lcm(z,k2(k3(k))||1n);let m=new Map();for(const [k,v] of A[1]){let p=k3(k),d=k2(p);if(!d){add(m,k,v.map(x=>z*x));continue;}let rr=p.reduce((s,x,i)=>s+x*v[2*i],0n),ii=p.reduce((s,x,i)=>s+x*v[2*i+1],0n);add(m,k,v.map((x,j)=>z/d*(d*x-p[j>>1]*(j%2?ii:rr))));}return reduce(A[0]*z,m)}
function conv(A,B){let a=Array.from(A[1],([k,v])=>[k3(k),v]),b=Array.from(B[1],([k,v])=>[k3(k),v]),m=new Map();for(const [p,u] of a)for(const [q,v] of b){let rr=u[0]*q[0]+u[2]*q[1]+u[4]*q[2],ii=u[1]*q[0]+u[3]*q[1]+u[5]*q[2];if(!rr&&!ii)continue;let k=key(p[0]+q[0],p[1]+q[1],p[2]+q[2]);let w=[ii*v[0]+rr*v[1],ii*v[1]-rr*v[0],ii*v[2]+rr*v[3],ii*v[3]-rr*v[2],ii*v[4]+rr*v[5],ii*v[5]-rr*v[4]];let old=m.get(k);if(old)for(let j=0;j<6;j++)old[j]+=w[j];else m.set(k,w);}for(const [k,v] of m)if(!v.some(x=>x))m.delete(k);return reduce(A[0]*B[0],m)}
function diff(A){let m=new Map();for(const [k,v] of A[1]){let d=k2(k3(k));if(d)add(m,k,v.map(x=>-d*x))}return reduce(1000n*A[0],m)}
function csqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y;}}
function norm(A,j,high=false){let s=0n;for(const [k,v] of A[1]){let d=k2(k3(k));if(high&&d<=4n)continue;s+=d**BigInt(j)*v.reduce((q,x)=>q+x*x,0n)}return (csqrt(s)+A[0]-1n)/A[0]}
const a=[init()],cache=new Map();
function N(n){let ops=[];for(let i=0;i<a.length;i++){let j=n-i;if(j<0||j>=a.length)continue;let key=i+","+j;if(!cache.has(key))cache.set(key,conv(a[i],a[j]));ops.push([cache.get(key),1n,1n]);}return proj(sum(ops))}
for(let n=1;n<=4;n++)a.push(sum([[N(n-1),1n,BigInt(n)],[diff(a[n-1]),1n,BigInt(n)]]));
for(let n=0;n<=8;n++){let ops=[[N(n),-1n,1n]];if(n<=4)ops.push([diff(a[n]),-1n,1n]);if(n<4)ops.push([a[n+1],BigInt(n+1),1n]);let r=sum(ops);console.log(n,r[1].size,...[3,4,5].map(j=>norm(r,j).toString()));}
function curl(k,v){let x=[];for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;x.push(-k[j]*v[2*l+1]+k[l]*v[2*j+1],k[j]*v[2*l]-k[l]*v[2*j]);}return x;}
function cross(u,v){let x=[];for(let i=0;i<3;i++){let j=(i+1)%3,l=(i+2)%3;x.push(u[j*2]*v[l*2]-u[j*2+1]*v[l*2+1]-u[l*2]*v[j*2]+u[l*2+1]*v[j*2+1],u[j*2]*v[l*2+1]+u[j*2+1]*v[l*2]-u[l*2]*v[j*2+1]-u[l*2+1]*v[j*2]);}return x;}
for(let n=0;n<3;n++){let den=1n;for(let i=1;i<=n+1;i++)den=lcm(den,a[i][0]*a[n+1-i][0]);let S=0n;for(let p0=0;p0<3;p0++)for(let p1=0;p1<3;p1++){let m=new Map();for(let i=1;i<=n+1;i++){let j=n+1-i,f=den/(a[i][0]*a[j][0]);for(const [ks,v] of a[i][1]){let k=k3(ks);if(k2(k)<=4n)continue;let H=curl(k,v).map(x=>-k[p0]*k[p1]*x*f);for(const [ls,w] of a[j][1]){let l=k3(ls),key=k.map((x,i)=>x+l[i]).join(','),c=cross(H,curl(l,w)),old=m.get(key);if(old)for(let k=0;k<6;k++)old[k]+=c[k];else m.set(key,c)}}}for(const v of m.values())S+=v.reduce((s,x)=>s+x*x,0n)}console.log(n,S.toString(),(den*den).toString());}
```

All prior physical allocation reservations untouched. Global regularity remains open.
