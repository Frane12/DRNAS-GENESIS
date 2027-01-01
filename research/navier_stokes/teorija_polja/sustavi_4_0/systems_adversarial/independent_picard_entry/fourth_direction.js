// Exact-rational Fourier Picard residual verifier; Node.js or plain ECMAScript BigInt.
// No input arc JSON required. Interval endpoints are integer multiples of 10^-24.
const S=10n**24n;
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero denom');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>[-a[0],a[1]],qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qs=(a,n,d=1)=>qm(a,Q(n,d));
const Z=()=>[Q(0),Q(0)],V=()=>[Z(),Z(),Z()],ca=(a,b)=>[qa(a[0],b[0]),qa(a[1],b[1])],cs=(a,n,d=1)=>a.map(x=>qs(x,n,d)),cm=(a,b)=>[qa(qm(a[0],b[0]),qn(qm(a[1],b[1]))),qa(qm(a[0],b[1]),qm(a[1],b[0]))],ci=a=>[a[1],qn(a[0])];
const va=(a,b)=>a.map((x,i)=>ca(x,b[i])), key=k=>k.join(','), n2=k=>k.reduce((a,b)=>a+b*b,0),nz=v=>v.some(a=>a.some(x=>x[0]!==0n));
function insert(M,k,v){let a=M.get(k);M.set(k,a?va(a,v):v)}
function conv(a,b){let k=a.k.map((x,i)=>x+b.k[i]),d=n2(k);if(!d)return null;let dot=a.v.reduce((s,x,i)=>ca(s,cs(x,b.k[i])),Z());let raw=b.v.map(x=>ci(cm(dot,x))); // -i dot(a,q) b
let kdot=raw.reduce((s,x,i)=>ca(s,cs(x,k[i])),Z());return {k,v:raw.map((x,i)=>ca(x,cs(kdot,-k[i],d)))}}
const initial=[];for(const [k,j] of [[[0,1,0],0],[[0,0,1],1],[[1,0,0],2]])for(const t of [-1,1]){let v=V();v[j]=[Q(0),Q(-t,2)];initial.push({k:k.map(x=>x*t),v,basis:'E'+n2(k),deg:1})}
for(const x of [-1,1])for(const y of [-1,1]){let v=V();v[2]=[Q(0),Q(y,4)];initial.push({k:[x,y,0],v,basis:'E2',deg:1})}
// Independent exact initial jet, A=d=1 and nu=1/10.
function fieldSum(arr){let M=new Map();for(let x of arr)insert(M,key(x.k),x.v);return [...M].filter(([s,v])=>nz(v)).map(([s,v])=>({k:s.split(',').map(Number),v}))}
function nonlinear(a,b){let arr=[];for(let x of a)for(let y of b){let f=conv(x,y);if(f)arr.push(f)}return fieldSum(arr)}
function lap(a){return a.map(x=>({k:x.k,v:x.v.map(v=>cs(v,-n2(x.k),10))}))}
function pair(a,b){let M=new Map(b.map(x=>[key(x.k),x.v])),sum=Q(0);for(let x of a){let y=M.get(key(x.k));if(!y)continue;for(let i=0;i<3;i++){let p=qa(qm(x.v[i][0],y[i][0]),qm(x.v[i][1],y[i][1]));sum=qa(sum,qs(p,n2(x.k)))}}return sum}
function initialJet(){let a=fieldSum(initial),b=fieldSum([...nonlinear(a,a),...lap(a)]),c=fieldSum([...nonlinear(a,b),...nonlinear(b,a),...lap(b)]);let z0=qs(pair(a,a),1,2),z1=pair(a,b),z2=qa(pair(b,b),pair(a,c));let f=x=>x.map(String).join('/');let result={Z:f(z0),Zprime:f(z1),Zsecond:f(z2)};if(result.Z!=='1/1'||result.Zprime!=='0/1'||result.Zsecond!=='303/400')throw Error('initial jet mismatch');return result}
// Analytic time basis t^p exp(-a*t/10), exact all-mode convolution.
function grouped(M){return [...M].filter(([s,v])=>nz(v)).map(([s,v])=>{let [kx,ky,kz,a,p,deg]=s.split(',').map(Number);return {k:[kx,ky,kz],a,p,deg,v}})}
function termAdd(M,t){insert(M,key([...t.k,t.a,t.p,t.deg]),t.v)}
function polyConv(A,B,M){for(const a of A)for(const b of B){let f=conv(a,b);if(f&&nz(f.v))termAdd(M,{...f,a:a.a+b.a,p:a.p+b.p,deg:a.deg+b.deg})}}
function integrate(A){let M=new Map();for(let t of A){let b=n2(t.k),d=b-t.a;if(d===0){termAdd(M,{...t,p:t.p+1,v:t.v.map(x=>cs(x,1,t.p+1))});continue}
 let coeff=Q(10,d);for(let j=t.p;j>=0;j--){let v=t.v.map(x=>x.map(q=>qm(q,coeff)));termAdd(M,{...t,p:j,v});if(j===0)termAdd(M,{...t,a:b,p:0,v:v.map(x=>cs(x,-1))});else coeff=qs(coeff,-10*j,d)}
 }return grouped(M)}
function derivative(A){let M=new Map();for(let t of A){if(t.p)termAdd(M,{...t,p:t.p-1,v:t.v.map(x=>cs(x,t.p))});if(t.a)termAdd(M,{...t,v:t.v.map(x=>cs(x,-t.a,10))})}return grouped(M)}
function exactApprox(order){let chunks=[initial.map(t=>({...t,a:n2(t.k),p:0}))];for(let n=2;n<=order;n++){let f=new Map();for(let i=1;i<n;i++)polyConv(chunks[i-1],chunks[n-i-1],f);chunks.push(integrate(grouped(f)))}
 let M=new Map();for(let i=1;i<=order;i++)for(let j=1;j<=order;j++)if(i+j===order+1||i+j===order+2)polyConv(chunks[i-1],chunks[j-1],M);
 let v=chunks.flat(),r=grouped(M);return {v,r,dv:derivative(v),dr:derivative(r),chunks:chunks.map(t=>t.length)}}
function floor(a,b){if(b<=0n)throw Error('bad floor divisor');let x=a/b;return a<0n&&a%b!==0n?x-1n:x}
const ceil=(a,b)=>-floor(-a,b), ivq=q=>[floor(q[0]*S,q[1]),ceil(q[0]*S,q[1])], iv=(n,d=1)=>ivq(Q(n,d));
const ia=(a,b)=>[a[0]+b[0],a[1]+b[1]], ineg=a=>[-a[1],-a[0]], isub=(a,b)=>ia(a,ineg(b));
function im(a,b){let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]],l=v.reduce((x,y)=>x<y?x:y),h=v.reduce((x,y)=>x>y?x:y);return[floor(l,S),ceil(h,S)]}
function idiv(a,n){n=BigInt(n);return n<0n?idiv(ineg(a),-n):[floor(a[0],n),ceil(a[1],n)]}
function expneg(x){ // x nonnegative interval; reciprocal of a positive Taylor series with rigorous geometric remainder.
 if(x[0]<0n||x[1]>=42n*S)throw Error('exp out of range');
 let t=iv(1),sum=iv(1);for(let n=1;n<=40;n++){t=idiv(im(t,x),n);sum=ia(sum,t)}
 let next=idiv(im(t,x),41),tail=ceil(next[1]*42n*S,42n*S-x[1]);let upper=sum[1]+tail;return[floor(S*S,upper),ceil(S*S,sum[0])];
}
function isqrt(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function sqrtceil(n){let x=isqrt(n);return x*x===n?x:x+1n}
function boundNorm(v,k2=1){let s=0n;for(let x of v){let m=(-x[0]>x[1]?-x[0]:x[1]);s+=m*m}return sqrtceil(ceil(s,BigInt(k2)))}
const flat=v=>v.flat(), empty=()=>Array.from({length:6},()=>[0n,0n]);
function ivadd(M,k,v){let a=M.get(k)??empty();M.set(k,a.map((x,i)=>ia(x,v[i])))}
const num=x=>Number(x)/Number(S);

const absmax=x=>-x[0]>x[1]?-x[0]:x[1];
function positiveMul(a,b){if(b[0]<0n)throw Error('negative basis');let l=a[0]>=0n?floor(a[0]*b[0],S):floor(a[0]*b[1],S),h=a[1]>=0n?ceil(a[1]*b[1],S):ceil(a[1]*b[0],S);return[l,h]}
const approx=exactApprox(4);console.error('generated',approx.chunks,approx.r.length,approx.dr.length);
function prep(A){
 let powers=[Q(1)];for(let i=1;i<=6;i++)powers.push(qm(powers[i-1],A));
 let basis=[],bmap=new Map(),groups=[],gmap=new Map();
 function compile(ts,kind){let out=[];for(let t of ts){let id=t.a+':'+t.p,b=bmap.get(id);if(b===undefined){b=basis.length;bmap.set(id,b);basis.push([t.a,t.p])}
 let gid=kind+'|'+key(t.k)+'|'+t.deg,g=gmap.get(gid);if(g===undefined){g=groups.length;gmap.set(gid,g);groups.push({kind,k2:n2(t.k),k:key(t.k),deg:t.deg})}
 for(let i=0;i<3;i++){if(t.v[i][0][0]!==0n)throw Error('unexpected real part');let q=qm(t.v[i][1],powers[t.deg]);if(q[0]===0n)continue;let c=ivq(q);out.push([g*3+i,b,c[0],c[1]])}
 }return out}
 let v=compile(approx.v,'v'),r=compile(approx.r,'r'),dv=compile(approx.dv,'v'),dr=compile(approx.dr,'r');
 return {basis,groups,main:v.concat(r),deriv:dv.concat(dr),terms:[v.length,r.length,dv.length,dr.length]}
}
function timeBasis(basis,t,rad){
 let lo=qa(t,qn(rad)),hi=qa(t,rad),times=[ivq(lo)[0],ivq(hi)[1]],midT=ivq(t),Es=new Map(),Ebs=new Map();
 let powM=[iv(1)],powB=[iv(1)];for(let p=1;p<=10;p++){powM.push(positiveMul(powM[p-1],midT));powB.push(positiveMul(powB[p-1],times))}
 let M=[],B=[];
 for(let [a,p] of basis){if(!Es.has(a)){Es.set(a,expneg(ivq(qs(t,a,10))));Ebs.set(a,[expneg(ivq(qs(hi,a,10)))[0],expneg(ivq(qs(lo,a,10)))[1]])}
 M.push(positiveMul(powM[p],Es.get(a)));B.push(positiveMul(powB[p],Ebs.get(a)))}
 return {M,B}
}
function assemble(terms,basis,size){let l=Array(size).fill(0n),h=Array(size).fill(0n);
 for(let [g,b,c,d] of terms){let [x,y]=basis[b];l[g]+=c*(c>=0n?x:y);h[g]+=d*(d>=0n?y:x)}
 return {l:l.map(x=>floor(x,S)),h:h.map(x=>ceil(x,S))}}
// Uniform amplitude via convex hull of exact Bernstein control vectors on [0,1] and [-1,0].
function choose(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c}
function scaledInterval(a,n,d){if(n<0n)return scaledInterval(ineg(a),-n,d);return[floor(a[0]*n,d),ceil(a[1]*n,d)]}
function controls(groups,degree,kind){let list=[];for(let sign of [1,-1])for(let i=1;i<=degree;i++){let V0=0n,Vminus=0n,shells=new Map(),mass=new Map();for(let [kk,{k2,byDegree}] of groups){let vec=[[0n,0n],[0n,0n],[0n,0n]];for(let [d,c] of byDegree){if(d>i)continue;let num=choose(i,d)*BigInt(sign===-1&&d%2?-1:1),den=choose(degree,d);for(let z=0;z<3;z++)vec[z]=ia(vec[z],scaledInterval(c[z],num,den))}
 let v=boundNorm(vec);V0+=v;Vminus+=boundNorm(vec,k2);shells.set(k2,(shells.get(k2)??0n)+v);if(kind==='v')mass.set(kk,v)}list.push({V0,Vminus,shells,mass})}return list}
function bounds(pre,t,rad,uniform=true){if(!uniform)throw Error('uniform only');let B=timeBasis(pre.basis,t,rad),size=3*pre.groups.length;
 let M=assemble(pre.main,B.M,size),D=rad[0]===0n?null:assemble(pre.deriv,B.B,size),radHi=ivq(rad)[1],degrees=[0n,0n,0n,0n,0n],VG=new Map(),RG=new Map();
 for(let i=0;i<pre.groups.length;i++){let {kind,k2,k,deg}=pre.groups[i],vec=[];
 for(let a=0;a<3;a++){let z=i*3+a,err=D?ceil(absmax([D.l[z],D.h[z]])*radHi,S):0n;vec.push([M.l[z]-err,M.h[z]+err])}
 let G=kind==='v'?VG:RG;if(!G.has(k))G.set(k,{k2,byDegree:new Map()});G.get(k).byDegree.set(deg,vec);if(kind==='v')degrees[deg]+=boundNorm(vec)
 }
 let VC=controls(VG,4,'v'),RC=controls(RG,6,'r'),V0=VC.reduce((x,a)=>x>a.V0?x:a.V0,0n),Vminus=VC.reduce((x,a)=>x>a.Vminus?x:a.Vminus,0n),R=RC.reduce((x,a)=>x>a.Vminus?x:a.Vminus,0n);
 let high=ceil(degrees[3]*degrees[4]+ceil(degrees[4]*degrees[4],2n),S);return {V0,r:R+high,Vminus,controls:VC,high,degree56:R,degrees}
}
function checkInitial(){for(let order of [1,2,3,4]){let M=new Map();for(let x of approx.v)if(x.deg===order&&x.p===0)insert(M,key(x.k),x.v);if(order>1&&[...M.values()].some(nz))throw Error('bad initial higher coefficient');} // verify exact ODE residual through order 3 by symbolic coefficient cancellation
 let L=new Map();for(let x of approx.dv)termAdd(L,x);for(let x of approx.v)termAdd(L,{...x,v:x.v.map(q=>cs(q,n2(x.k),10))});
 for(let a of approx.v)for(let b of approx.v)if(a.deg+b.deg<=4){let f=conv(a,b);if(f&&nz(f.v))termAdd(L,{...f,a:a.a+b.a,p:a.p+b.p,deg:a.deg+b.deg,v:f.v.map(q=>cs(q,-1))})}
 if(grouped(L).length)throw Error('fourth Picard equation not exact');
}
function shellCoefficient(a,beta,Cnum,Cden){let cap=ceil(a.V0*a.V0,beta*beta),classic=ceil(a.V0*a.V0,4n*beta);if(cap>10000n)return classic;let c=0n;
 for(let n=1n;n<=cap;n++){let rhi=sqrtceil(n*S*S),sum=0n;for(let [m,v] of a.shells){let shi=sqrtceil(BigInt(m)*S*S),slo=isqrt(BigInt(m)*S*S);let x=ceil(Cnum*(shi+ceil(n*S*S,slo)),Cden),w=x<rhi?x:rhi;sum+=ceil(v*w,S)}
 let c1=sum-beta*n;if(c1>c)c=c1;
 }return c<classic?c:classic}
// Direction-resolved mixed column bound from paired pointwise Leray Lemma 2.
// All row factors are outward integer bounds with L=10^6.
const Pmodes=[...new Set(approx.v.map(t=>key(t.k)))],pv=Pmodes.map(k=>k.split(',').map(Number)),Lrow=1000000n,Pmass=1000000000n,Qcut=5n;
const rows=[];for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++){
 if(x<0||(x===0&&y<0)||(x===0&&y===0&&z<=0))continue;let q=[x,y,z],q2=n2(q);if(!q2||q2>25)continue;
 let a=new Uint32Array(pv.length);
 for(let i=0;i<pv.length;i++){let p=pv[i],p2=n2(p),d=p.reduce((s,v,j)=>s+v*q[j],0),r2=Math.max(p2,q2),s2=Math.min(p2,q2);
  let fn=sign=>{let h2=p2+q2+2*sign*d;if(h2===0)return 0n;let cap=sqrtceil(BigInt(q2)*Lrow*Lrow);if(h2<r2-s2)return cap;let n=BigInt(r2)*BigInt(p2*q2-d*d)*Lrow*Lrow,den=BigInt(p2*h2),v=sqrtceil(ceil(n,den));return v<cap?v:cap};
  a[i]=Number(ceil(fn(1)+fn(-1),2n))
 }rows.push({q2:BigInt(q2),a})
}
function directionCoefficient(a,beta,Cnum,Cden){let old=shellCoefficient(a,beta,Cnum,Cden),classic=ceil(a.V0*a.V0,4n*beta);if(a.V0>2n*beta*Qcut)return old;
 let tail=Qcut*a.V0-beta*Qcut*Qcut,c=tail>0n?tail:0n;
 let m=new Float64Array(Pmodes.length);let total=0;for(let i=0;i<m.length;i++){m[i]=Number(ceil((a.mass.get(Pmodes[i])??0n)*Pmass,S));total+=m[i]}
 // all sums are nonnegative integers; bound every floating integer product/sum by safe integer.
 if(!Number.isSafeInteger(total)||!Number.isSafeInteger(total*Number(Qcut*Lrow)))throw Error('unsafe integer accumulator');
 for(let row of rows){let sum=0;for(let i=0;i<m.length;i++)sum+=m[i]*row.a[i];if(!Number.isSafeInteger(sum))throw Error('unsafe column');let rhs=ceil(BigInt(sum)*S,Pmass*Lrow)-beta*row.q2;if(rhs>c)c=rhs}
 return c<old?c:old
}
function verify(A,T,N,uniform=true,Cnum=77n,Cden=200n,marginMilli=2n){let pre=prep(A),nu=S/10n,threshold=floor(nu*Cden,Cnum),dt=Q(T[0],T[1]*BigInt(N)),half=qs(dt,1,2),dtHi=ivq(dt)[1],E=0n,maxE=0n,maxV=0n,maxR=0n,resInt=0n,amp=S,tubeRadius=S,minBeta=nu,maxEta=0n;
 for(let j=0;j<N;j++){let t=qs(dt,2*j+1,2),a=bounds(pre,t,half,uniform);maxV=maxV>a.V0?maxV:a.V0;maxR=maxR>a.r?maxR:a.r;
  let eta=E+S*marginMilli/1000n,beta=nu-ceil(Cnum*eta,Cden)-S/1000n;if(beta<=0n)throw Error('beta failed '+j);minBeta=minBeta<beta?minBeta:beta;maxEta=maxEta>eta?maxEta:eta;
  let c=a.controls.reduce((v,b)=>{let x=directionCoefficient(b,beta,Cnum,Cden);return x>v?x:v},0n),ch=ceil(c*dtHi,S),rh=ceil(a.r*dtHi,S);if(ch>=S)throw Error('invalid step');
  E=ceil((E+rh)*S,S-ch);amp=ceil(amp*S,S-ch);resInt+=rh;maxE=maxE>E?maxE:E;if(E>=eta)throw Error('bootstrap failed '+j+' '+num(E));let slack=floor((eta-E)*S,2n*amp);tubeRadius=tubeRadius<slack?tubeRadius:slack;
 }
 let x=bounds(pre,T,Q(0),uniform).Vminus,entry=x+E,slack=threshold-entry;let radius=slack>0n?floor(slack*S,2n*amp):0n;radius=radius<tubeRadius?radius:tubeRadius;let tubeError=E+ceil(amp*radius,S),tubeEntry=x+tubeError;if(radius>0n&&!(tubeEntry<threshold))throw Error('tube check');
 return {coefficient:Cnum.toString()+'/'+Cden.toString(),thresholdNumerator:threshold.toString(),marginMilli:marginMilli.toString(),minBeta:num(minBeta),maxEta:num(maxEta),amplificationUpper:num(amp),radiusLower:num(radius),radiusNumerator:radius.toString(),tubeEntryUpper:num(tubeEntry),tubeEntryNumerator:tubeEntry.toString(),uniformAmplitude:uniform,A:A.map(String).join('/'),T:T.map(String).join('/'),N,approxFinalUpper:num(x),errorUpper:num(E),maxErrorUpper:num(maxE),residualIntegralUpper:num(resInt),maxV0:num(maxV),maxResidual:num(maxR),entryUpper:num(entry),entryNumerator:entry.toString(),denominator:S.toString(),PASS:entry<threshold,compiledTerms:pre.terms}
}
checkInitial();
let out={initialJet:initialJet(),method:'exact rational fourth Picard + Bernstein amplitude controls + exact degree-five/six residual + directional mixed columns',termCounts:approx.chunks,residualTerms:approx.r.length,results:[]};
for(const [a,t,N,margin] of [[Q(1,7),Q(12),1200,3n]]){try{let r=verify(a,t,N,true,77n,200n,margin);out.results.push(r);console.log(JSON.stringify(r));}catch(e){let r={A:a.map(String).join('/'),T:t.map(String).join('/'),uniformAmplitude:true,PASS:false,reason:e.message};out.results.push(r);console.log(JSON.stringify(r));}}console.log(JSON.stringify(out,null,2));
