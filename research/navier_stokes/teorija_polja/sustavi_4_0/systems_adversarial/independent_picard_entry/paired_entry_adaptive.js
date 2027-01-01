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
const second=new Map();
for(const a of initial)for(const b of initial){let f=conv(a,b);if(!f)continue;let m=n2(a.k)+n2(b.k);insert(second,key([...f.k,m]),f.v)}
const v2=[...second].filter(([s,v])=>nz(v)).map(([s,v])=>{let [x,y,z,m]=s.split(',').map(Number),k=[x,y,z];return{k,v,basis:'I'+n2(k)+':'+m,deg:2}});
const terms=[...initial,...v2],res=new Map();
for(const a of terms)for(const b of terms){if(a.deg===1&&b.deg===1)continue;let f=conv(a,b);if(!f)continue;let ids=[a.basis,b.basis].sort();insert(res,key(f.k)+'|'+ids.join('*')+'|'+(a.deg+b.deg),f.v)}
const rterms=[...res].filter(([s,v])=>nz(v)).map(([s,v])=>{let[k,ids,deg]=s.split('|');return{k:k.split(',').map(Number),v,bases:ids.split('*'),deg:Number(deg)}});
const basisIds=[...new Set(terms.map(x=>x.basis))];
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
function evalBasis(t,rad,T){ // midpoint t and halfwidth rad are exact rational. Enclose full time slab by derivative bounds.
 let B=new Map(), E=new Map();const getE=k=>{if(!E.has(k))E.set(k,expneg(ivq(qs(t,k,10))));return E.get(k)};
 for(const id of basisIds){
  let a=id[0],n=id.slice(1).split(':').map(Number),k=n[0],mid,L;
  if(a==='E'){mid=getE(k);L=Q(k,10)}
  else{let m=n[1];mid=k===m?im(ivq(t),getE(k)):idiv(im(iv(10),isub(getE(m),getE(k))),k-m);
   // derivative I'=exp(-m t/10) - k I/10 with 0<=I<=T
   let d=qs(T,k,10);L=d[0]>d[1]?d:Q(1);
  }
  let err=ivq(qm(rad,L))[1];B.set(id,[mid[0]-err>0n?mid[0]-err:0n,mid[1]+err])
 }
 return B
}
function prepare(A){let powers=[Q(1)];for(let i=1;i<=4;i++)powers.push(qm(powers[i-1],A));
 const fix=t=>({...t,k:key(t.k),k2:n2(t.k),coeff:flat(t.v).map(q=>ivq(qm(q,powers[t.deg])))});
 return {v:terms.map(fix),r:rterms.map(fix)}
}
function bounds(pre,B,uniform=false){let V=new Map(),R=new Map(),totalV=0n,totalR=0n;for(const t of pre.v)ivadd(V,uniform?t.k+'|'+t.deg:t.k,t.coeff.map(x=>im(x,B.get(t.basis))));let prod=new Map();
 for(const t of pre.r){let id=t.bases.join('*');if(!prod.has(id))prod.set(id,im(B.get(t.bases[0]),B.get(t.bases[1])));let b=prod.get(id);ivadd(R,uniform?t.k+'|'+t.deg:t.k,t.coeff.map(x=>im(x,b)))}
 for(const [k,v] of V)totalV+=boundNorm(v);for(const [k,v] of R)totalR+=boundNorm(v,n2(k.split('|')[0].split(',').map(Number)));
 return {V0:totalV,r:totalR,V}
}
function verify(A,T,N,uniform=false,Cnum=77n,Cden=200n,marginMilli=2n){let pre=prepare(A),nu=S/10n,threshold=floor(nu*Cden,Cnum),dt=Q(T[0],T[1]*BigInt(N)),half=qs(dt,1,2),dtHi=ivq(dt)[1],E=0n,maxE=0n,maxV=0n,maxR=0n,resInt=0n,amp=S,tubeRadius=S,minBeta=nu,maxEta=0n;
 for(let j=0;j<N;j++){let t=qs(dt,2*j+1,2),a=bounds(pre,evalBasis(t,half,T),uniform);maxV=maxV>a.V0?maxV:a.V0;maxR=maxR>a.r?maxR:a.r;
  let eta=E+S*marginMilli/1000n,beta=nu-ceil(Cnum*eta,Cden)-S/1000n;if(beta<=0n)throw Error('beta failed '+j);minBeta=minBeta<beta?minBeta:beta;maxEta=maxEta>eta?maxEta:eta;
  let c=ceil(a.V0*a.V0,4n*beta),ch=ceil(c*dtHi,S),rh=ceil(a.r*dtHi,S);if(ch>=S)throw Error('invalid step');
  E=ceil((E+rh)*S,S-ch);amp=ceil(amp*S,S-ch);resInt+=rh;maxE=maxE>E?maxE:E;if(E>=eta)throw Error('bootstrap failed '+j+' '+num(E));let slack=floor((eta-E)*S,2n*amp);tubeRadius=tubeRadius<slack?tubeRadius:slack;
 }
 let final=bounds(pre,evalBasis(T,Q(0),T),uniform);let x=0n;for(const [k,v] of final.V)x+=boundNorm(v,n2(k.split('|')[0].split(',').map(Number)));
 let entry=x+E;let slack=threshold-entry;let radius=slack>0n?floor(slack*S,2n*amp):0n;radius=radius<tubeRadius?radius:tubeRadius;let tubeError=E+ceil(amp*radius,S),tubeEntry=x+tubeError;if(radius>0n&&!(tubeEntry<threshold))throw Error('tube check');return {coefficient:Cnum.toString()+'/'+Cden.toString(),thresholdNumerator:threshold.toString(),marginMilli:marginMilli.toString(),minBeta:num(minBeta),maxEta:num(maxEta),amplificationUpper:num(amp),radiusLower:num(radius),radiusNumerator:radius.toString(),tubeEntryUpper:num(tubeEntry),tubeEntryNumerator:tubeEntry.toString(),uniformAmplitude:uniform,A:A.map(String).join('/'),T:T.map(String).join('/'),N,approxFinalUpper:num(x),errorUpper:num(E),maxErrorUpper:num(maxE),residualIntegralUpper:num(resInt),maxV0:num(maxV),maxResidual:num(maxR),entryUpper:num(entry),entryNumerator:entry.toString(),denominator:S.toString(),PASS:entry<threshold}
}
let out={initialJet:initialJet(),method:'exact rational second-Picard Fourier field + outward interval residual and bootstrap',modes_v1:initial.length,modes_v2_terms:v2.length,residual_terms:rterms.length,bases:basisIds.length,results:[]};
for(const [a,t,N] of [[Q(1,11),Q(6),600],[Q(1,10),Q(7),700],[Q(1,10),Q(8),800],[Q(1,9),Q(8),800]]){try{let r=verify(a,t,N,true);out.results.push(r);console.log(JSON.stringify(r));}catch(e){let r={A:a.map(String).join('/'),T:t.map(String).join('/'),uniformAmplitude:true,PASS:false,reason:e.message};out.results.push(r);console.log(JSON.stringify(r));}}console.log(JSON.stringify(out,null,2));