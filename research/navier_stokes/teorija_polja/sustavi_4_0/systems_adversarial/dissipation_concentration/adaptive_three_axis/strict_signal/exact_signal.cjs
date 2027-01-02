function exactPilot(request=null){
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a||1n}
function R(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,ra=a=>[abs(a[0]),a[1]],zero=a=>a[0]===0n;
const str=a=>a[1]===1n?a[0].toString():a[0]+"/"+a[1], num=a=>Number(a[0])/Number(a[1]), z=R(0);
const C=(re,im=0)=>[R(re),R(im)],cz=()=>C(0);
const ca=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],cn=x=>[neg(x[0]),neg(x[1])],cs=(x,y)=>ca(x,cn(y)),cm=(x,y)=>[sub(mul(x[0],y[0]),mul(x[1],y[1])),add(mul(x[0],y[1]),mul(x[1],y[0]))],cr=(x,r)=>[mul(x[0],r),mul(x[1],r)],cc=x=>[x[0],neg(x[1])],norm=x=>add(mul(x[0],x[0]),mul(x[1],x[1])),l1=x=>add(ra(x[0]),ra(x[1])),iszero=x=>zero(x[0])&&zero(x[1]);
const vs=()=>[cz(),cz(),cz()],va=(x,y)=>x.map((a,i)=>ca(a,y[i])),vr=(x,r)=>x.map(a=>cr(a,r)),cross=(a,b)=>a.map((_,i)=>cs(cm(a[(i+1)%3],b[(i+2)%3]),cm(a[(i+2)%3],b[(i+1)%3]))),dot=(k,v)=>v.reduce((q,x,i)=>ca(q,cr(x,R(k[i]))),cz()),qf=k=>k.reduce((a,x)=>a+x*x,0);
const key=k=>k.join(","),keyv=k=>k.split(",").map(Number);
function put(m,k,v){let a=va(m.get(key(k))??vs(),v);if(a.every(iszero))m.delete(key(k));else m.set(key(k),a)}
function plus(a,b){let m=new Map(a);for(const [k,v]of b)put(m,keyv(k),v);return m}
function scale(a,r){let m=new Map;for(const [k,v]of a)put(m,keyv(k),vr(v,r));return m}
const proj=(k,v)=>{let q=qf(k);if(!q)return v;let d=dot(k,v);return v.map((x,i)=>cs(x,cr(d,R(k[i],q))))}
const curl=(k,v)=>cross(k.map(x=>C(x)),v).map(x=>cm(C(0,1),x));
function cut(a,K,inside=true){return new Map([...a].filter(([s])=>keyv(s).every((x,i)=>Math.abs(x)<=K[i])===inside))}
function rhs(a,b){let m=new Map;for(const [p,u] of a)for(const [q,v] of b){let k=keyv(p).map((x,i)=>x+keyv(q)[i]);put(m,k,cross(u,curl(keyv(q),v)))}return new Map([...m].map(([s,v])=>[s,proj(keyv(s),v)]))}
function linear(a,nu){let m=new Map;for(const [s,v]of a)put(m,keyv(s),vr(v,neg(mul(nu,R(qf(keyv(s)))))));return m}
const full=(a,nu)=>plus(rhs(a,a),linear(a,nu));
function energy(a,p=0){let s=z;for(const [k,v] of a){let f=R(BigInt(qf(keyv(k)))**BigInt(p));for(const x of v)s=add(s,mul(f,norm(x)))}return div(s,R(2))}
function cosine(k,v){let u=new Map;put(u,k,v.map(x=>cr(C(x),R(1,2))));put(u,k.map(x=>-x),v.map(x=>cr(C(x),R(1,2))));return u}
function inner(a,b){let s=z;for(const [k,v] of a){let w=b.get(k)??vs();for(let i=0;i<3;i++)s=add(s,cm(cc(v[i]),w[i])[0])}return s}
function rk(a,nu,h,K){let F=v=>cut(full(v,nu),K),k1=F(a),v2=plus(a,scale(k1,div(h,R(2)))),k2=F(v2),v3=plus(a,scale(k2,div(h,R(2)))),k3=F(v3),v4=plus(a,scale(k3,h)),k4=F(v4);let b=plus(a,scale(plus(plus(k1,scale(k2,R(2))),plus(scale(k3,R(2)),k4)),div(h,R(6))));let work=mul(div(h,R(6)),add(add(inner(a,k1),mul(R(2),inner(v2,k2))),add(mul(R(2),inner(v3,k3)),inner(v4,k4))));let stages=[a,v2,v3,v4].map((v,i)=>add(inner(v,[k1,k2,k3,k4][i]),mul(mul(R(2),nu),energy(v,1))));return {b,work,stages,defect:sub(sub(energy(b),energy(a)),work)}}
function hermite(a,b,nu,h,K){let f0=cut(full(a,nu),K),f1=cut(full(b,nu),K),c0=a,c1=scale(f0,h),c2=plus(scale(plus(b,scale(a,R(-1))),R(3)),scale(plus(scale(f0,R(2)),f1),neg(h))),c3=plus(scale(plus(a,scale(b,R(-1))),R(2)),scale(plus(f0,f1),h));return [c0,c1,c2,c3]}
function polynomialResidual(c,h,nu){let out=Array.from({length:7},()=>new Map);
for(let i=0;i<4;i++){out[i]=plus(out[i],scale(linear(c[i],nu),R(-1)));if(i>0)out[i-1]=plus(out[i-1],scale(c[i],div(R(i),h)));for(let j=0;j<4;j++)out[i+j]=plus(out[i+j],scale(rhs(c[i],c[j]),R(-1)))}return out}
function squareTime(poly,h,K,inside){let total=z;for(let i=0;i<poly.length;i++)for(let j=0;j<poly.length;j++){let v=cut(poly[i],K,inside),w=cut(poly[j],K,inside);total=add(total,div(inner(v,w),R(i+j+1)))}return mul(total,h)}
function xResidualUpper(poly,h){let s=z;for(let i=0;i<poly.length;i++)for(const [k,v]of poly[i]){if(qf(keyv(k))===0){if(v.some(x=>!iszero(x)))return null;continue}for(let x of v)s=add(s,div(l1(x),R(i+1)))}return mul(s,h)}
function Aupper(c){let a=z;for(let p of c)for(const v of p.values())for(const x of v)a=add(a,l1(x));return a}
function pow(a,n){let b=R(1);while(n){if(n%2)b=mul(a,b);a=mul(a,a);n=Math.floor(n/2)}return b}
function expUpper(x){let m=1;while(cmp(div(x,R(m)),R(1,2))>0){m*=2;if(m>1024)return null}return pow(div(R(1),sub(R(1),div(x,R(m)))),m)}
function cert(c,h,nu,x0=R(0),tol=div(nu,R(2))){let r=polynomialResidual(c,h,nu),res=xResidualUpper(r,h);let A=Aupper(c);let ex=expUpper(div(mul(mul(R(4),h),mul(A,A)),nu));if(!res||!ex)return {status:"UNKNOWN"};let bound=mul(ex,add(x0,res));return {status:cmp(bound,tol)<0?"CERT_PASS_INTERVAL":"UNKNOWN",bound:str(bound),bound_decimal:num(bound),residual_upper:str(res),threshold:str(tol)}}
if(request){
  const parse=v=>{if(typeof v==="number"){if(!Number.isSafeInteger(v))throw Error("use rational strings");return R(v)}const p=String(v).split("/");if(p.length>2)throw Error("bad rational");return R(p[0],p[1]??"1")};
  const showVec=v=>v.map(x=>[str(x[0]),str(x[1])]);
  if(request.complete!==true)return {status:"UNKNOWN_INPUT",reason:"original input not declared finite complete"};
  let M=new Map;for(const m of request.modes){if(m.k.length!==3||!m.k.every(Number.isSafeInteger))throw Error("invalid mode");put(M,m.k,m.value.map(x=>[parse(x[0]),parse(x[1])]))}
  for(const [s,v]of M){let k=keyv(s);if(!iszero(dot(k,v)))return {status:"INVALID_INPUT",reason:"non-solenoidal",k};let w=M.get(key(k.map(x=>-x)))??vs();if(v.some((x,i)=>!iszero(cs(cc(x),w[i]))))return {status:"INVALID_INPUT",reason:"non-real",k};if(qf(k)===0&&v.some(x=>!iszero(x)))return {status:"UNKNOWN_MEAN",reason:"mean-zero theorem not applied"}}
  let K=request.K;if(K.length!==3||!K.every(x=>Number.isSafeInteger(x)&&x>=0))throw Error("bad K");let outside=cut(M,K,false),tol=parse(request.l2_tol??"0");
  if(cmp(tol,R(0))<0)throw Error("negative error tolerance");
  if(outside.size){let omitted=mul(R(2),energy(outside));return {status:cmp(omitted,mul(tol,tol))>0?"CERT_REFINE_INPUT":"UNKNOWN_INPUT_TAIL",omitted_L2_squared:str(omitted),tol_squared:str(mul(tol,tol)),excluded_modes:outside.size,needed_K:K.map((n,i)=>Math.max(n,...[...M.keys()].map(s=>Math.abs(keyv(s)[i]))))}}
  let nu=parse(request.nu),h=parse(request.h);if(cmp(nu,R(0))<=0||cmp(h,R(0))<=0)throw Error("positive nu/h required");
  let step=rk(M,nu,h,K),poly=hermite(M,step.b,nu,h,K),res=polynomialResidual(poly,h,nu),tr=squareTime(res,h,K,true),sp=squareTime(res,h,K,false);
  let E0=energy(M),E1=energy(step.b),D=sub(sub(E1,E0),div(mul(tol,tol),R(2))),timeWitness=cmp(D,R(0))>0&&cmp(mul(D,D),mul(mul(R(2),E0),mul(tol,tol)))>0;
  let rt=request.residual_sq_tol!==undefined?parse(request.residual_sq_tol):null;if(rt&&cmp(rt,R(0))<0)throw Error("negative residual tolerance");
  let xt=request.xminus1_tol!==undefined?parse(request.xminus1_tol):div(nu,R(2));if(cmp(xt,R(0))<=0)throw Error("positive xminus1 tolerance required");if(cmp(xt,div(nu,R(2)))>0)xt=div(nu,R(2));
  let pass=cert(poly,h,nu,R(0),xt);
  return {status:timeWitness?"CERT_REFINE_TIME":pass.status,energy:{E0:str(E0),E1:str(E1),stageErrors:step.stages.map(str),defect:str(step.defect),strict_time_error_above_l2_tol:timeWitness,l2_tol:str(tol)},residual:{retained_L2_squared:str(tr),outside_L2_squared:str(sp),strict_retained_residual_exceeds_declared_tol:rt?cmp(tr,rt)>0:null,strict_outside_residual_exceeds_declared_tol:rt?cmp(sp,rt)>0:null,threshold:rt?str(rt):null},interval:pass,endpoint:[...step.b].map(([s,v])=>({k:keyv(s),value:showVec(v)}))};
}
const kp=[10,10,10],kq=[-9,-8,-7],kr=[1,2,3],a=[2,-1,-1],b=[1,-2,1],U=plus(cosine(kp,a),cosine(kq,b)),V=plus(cosine(kp,b),cosine(kq,b)),nu=R(1,100),K=[3,3,3],uLow=full(U,nu).get(key(kr))??vs(),vLow=full(V,nu).get(key(kr))??vs();
const hidden={E:[str(energy(U)),str(energy(V))],Z:[str(energy(U,1)),str(energy(V,1))],coarseZero:cut(U,K).size===0&&cut(V,K).size===0,missingZ:str(energy(cut(U,K,false),1)),sineU:uLow.map(x=>str(mul(x[1],R(-2)))),sineV:vLow.map(x=>str(mul(x[1],R(-2)))),proof:"input gate REFINE_SPACE; matching coarse state is not evidence original input is zero"};
const heat=cosine([1,0,0],[0,1,0]),h=R(4),k=[2,2,2],bad=rk(heat,R(1),h,k);
const time={E0:str(energy(heat)),E1:str(energy(bad.b)),stages:bad.stages.map(str),discreteWork:str(bad.work),defect:str(bad.defect),strictEnergyIncrease:cmp(energy(bad.b),energy(heat))>0,expectedHeatAmplitude:"exp(-4)>0; RK4 amplitude=5"};
const mid=scale(heat,R(-1,3)),midpointLedger=add(sub(energy(mid),energy(heat)),mul(R(8),energy(scale(plus(heat,mid),R(1,2)),1)));
const midpoint={energyLedger:str(midpointLedger),midAmplitude:"-1/3",exactAmplitude:"exp(-4) > 0",strictAmplitudeMismatch:true};
const hu=hermite(heat,bad.b,R(1),h,k),rr=polynomialResidual(hu,h,R(1));
const residual={retained:str(squareTime(rr,h,k,true)),outside:str(squareTime(rr,h,k,false))};
const small=scale(heat,R(1,100)),sh=R(1,100),step=rk(small,R(1,5),sh,k),hc=hermite(small,step.b,R(1,5),sh,k);
const accepted=cert(hc,sh,R(1,5));const rejected=cert(hu,h,R(1));
const polyU=[U,new Map,new Map,new Map],rU=polynomialResidual(polyU,R(1,100),nu);
const spatial={retained:str(squareTime(rU,R(1,100),[10,10,10],true)),outside:str(squareTime(rU,R(1,100),[10,10,10],false))};
return {hidden,time,midpoint,residual,small_interval:accepted,large_interval:rejected,stationary_reconstruction_of_U:spatial}
}
const fs=require('node:fs');
const request=process.argv[2]?JSON.parse(fs.readFileSync(process.argv[2],'utf8')):null;
console.log(JSON.stringify(exactPilot(request),null,2));
