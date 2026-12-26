const result=(()=>{
let D=1n<<80n,J=20,L=2*J+1,H=500n,V=1000n,ORD=10,nu=3n,steps=470;
let abs=x=>x<0n?-x:x,ceil=(x,y)=>(x+y-1n)/y,fl=(x,y)=>x>=0n?x/y:-ceil(-x,y),up=(x,y)=>-fl(-x,y);
let I=(a,b=1)=>[fl(BigInt(a)*D,BigInt(b)),up(BigInt(a)*D,BigInt(b))],A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],S=(x,y)=>A(x,N(y)),M=(x,y)=>{let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(v[0],D),up(v[3],D)]},Div=(x,y)=>{if(y[0]<=0n&&y[1]>=0n)throw Error('division');let z=[fl(x[0]*D,y[0]),fl(x[0]*D,y[1]),fl(x[1]*D,y[0]),fl(x[1]*D,y[1])].sort((a,b)=>a<b?-1:a>b?1:0);let q=[up(x[0]*D,y[0]),up(x[0]*D,y[1]),up(x[1]*D,y[0]),up(x[1]*D,y[1])].sort((a,b)=>a<b?-1:a>b?1:0);return[z[0],q[3]]},Sq=x=>{let v=M(x,x);if(x[0]<=0n&&x[1]>=0n)v[0]=0n;return v},sy=x=>[-x,x],sup=x=>abs(x[0])>abs(x[1])?abs(x[0]):abs(x[1]),to=x=>x.map(y=>Number(y)/Number(D));
function bpoly(step){let terms=D,b0=D;for(let n=1;n<=24;n++){terms=-terms*27n*BigInt(step)/(V*H*BigInt(n));b0+=terms;}let b=[b0];for(let n=1;n<=ORD;n++)b.push(-b[n-1]*27n/(V*H*BigInt(n)));return b}
function center(m,C,E,b){let pol=[C];let get=(n,j)=>j<-J||j>J?0n:pol[n][j+J];let lam=j=>BigInt(m*m+9*j*j);
for(let n=0;n<ORD;n++){let r=[];for(let j=-J;j<=J;j++){let conv=0n;for(let i=0;i<=n;i++)conv+=b[i]*(get(n-i,j-1)-get(n-i,j+1));r.push((BigInt(m)*V*conv-nu*lam(j)*get(n,j)*D)/(H*V*D*BigInt(n+1)));}pol.push(r)}
let resid=0n,norm=0n;for(let n=0;n<=2*ORD;n++){for(let j=-J-1;j<=J+1;j++){let conv=0n;for(let i=Math.max(0,n-ORD);i<=Math.min(ORD,n);i++)conv+=b[i]*(get(n-i,j-1)-get(n-i,j+1));let r=(n<ORD?BigInt(n+1)*get(n+1,j)*H*V*D:0n)-BigInt(m)*V*conv+(n<=ORD?nu*lam(j)*get(n,j)*D:0n);resid+=abs(r)*(1n<<BigInt(Math.abs(j)));if(n<=ORD)norm+=abs(get(n,j))*(1n<<BigInt(Math.abs(j)));}}
let Ru=ceil(resid,H*V*D), eb=ceil(4n*BigInt(m)*128n*norm,H*D),Eout=ceil((E+Ru+eb)*H,H-4n*BigInt(m));
let box=[];for(let j=-J;j<=J;j++){let lo=pol[0][j+J],hi=lo;for(let n=1;n<=ORD;n++){let a=pol[n][j+J];if(a<0n)lo+=a;else hi+=a}let e=ceil(Eout,1n<<BigInt(Math.abs(j)));box.push([lo-e,hi+e])}
let next=pol[0].map((_,j)=>pol.reduce((s,r)=>s+r[j],0n));return{box,Eout,next}}
function obs(cs,b){let bp=[b[0]-128n,b[0]+128n];for(let n=1;n<=ORD;n++){if(b[n]<0n)bp[0]+=b[n];else bp[1]+=b[n]}
let moments=[0,1,2,3].map(p=>M(I(2*9**p),Sq(bp))),P=I(0),GA=I(0),rows=[],tails=[];
for(let i=0;i<2;i++){let m=i+1,c=cs[i],lam=j=>m*m+9*j*j,C=j=>Math.abs(j)<=J?c.box[j+J]:sy(ceil(c.Eout,1n<<BigInt(Math.abs(j))));
for(let j=-J;j<=J;j++)for(let p=0;p<4;p++)moments[p]=A(moments[p],M(I(2*lam(j)**p),Sq(C(j))));
let k=J+1;for(let p=0;p<4;p++){let tail=up(12n*BigInt(lam(k)**p)*c.Eout*c.Eout,D*(1n<<BigInt(2*k)));moments[p]=A(moments[p],[0n,tail])}
for(let j=-J;j<=J;j++){let l=lam(j),ll=lam(j+1),F=M(I(2*m),M(bp,M(C(j),C(j+1)))),Fq=M(I(2*m*m),M(Sq(bp),A(S(Sq(C(j)),Sq(C(j+1))),S(M(C(j-1),C(j+1)),M(C(j),C(j+2)))))),Fv=N(M(I(3*(9+l+ll),1000),F));P=A(P,M(I(ll-l),F));GA=A(GA,M(I(ll*ll-l*l),F));rows.push([l,ll,F,Fq,Fv]);}
let HH=up(6n*c.Eout*c.Eout,D*(1n<<BigInt(2*(k-2)))),Ft=2n*BigInt(m)*HH,Fqt=8n*BigInt(m*m)*HH,Fvt=ceil(3n*BigInt(9+2*lam(k+1))*Ft,1000n);P=A(P,sy(BigInt(18*k+9)*Ft));GA=A(GA,sy(BigInt(2*lam(k+1)**2)*Ft));tails.push([Ft,Fqt,Fvt]);}
let[U,Z,AA,B]=moments,c=Div(Z,U),g=Div(M(I(2),S(P,M(I(3,1000),AA))),Z),k=A(g,M(I(6,1000),c)),net=S(S(Div(GA,AA),M(I(3,1000),A(Div(B,AA),c))),g),Sw=I(0),Sqw=I(0),Sv=I(0),Sm=I(0),w=l=>Div(I(l),A(I(l),c)),wp=l=>N(M(k,M(w(l),S(I(1),w(l)))));
for(let[l,ll,F,Fq,Fv]of rows){let diff=S(w(ll),w(l));Sw=A(Sw,M(F,diff));Sqw=A(Sqw,M(Fq,diff));Sv=A(Sv,M(Fv,diff));Sm=A(Sm,M(F,S(wp(ll),wp(l))))}for(let[Ft,Fqt,Fvt]of tails){Sw=A(Sw,sy(Ft));Sqw=A(Sqw,sy(Fqt));Sv=A(Sv,sy(Fvt));Sm=A(Sm,sy(ceil(sup(k)*Ft,2n*D)))}
let Sp=A(A(Sqw,Sv),Sm),T=Div(Sw,U),Q=Div(Sqw,U),Tp=Div(A(Sp,M(I(6,1000),M(c,Sw))),U);
return {U,Z,c,K:Div(M(U,AA),Sq(Z)),g,net,T,Q,Tp,Sp:Div(Sp,U)}}

let anchors={},heatcache={};
function ep(x){let key=x.join(":");if(heatcache[key])return heatcache[key];let ep1=y=>{let v=I(1),sum=I(1),yy=Div([y,y],I(64));for(let n=1;n<=24;n++){v=N(Div(M(v,yy),I(n)));sum=A(sum,v)}sum=A(sum,sy(2n));for(let i=0;i<6;i++)sum=Sq(sum);return sum};let lo=ep1(x[1]),hi=ep1(x[0]);return heatcache[key]=[lo[0],hi[1]]}
function bpbox(b){let bp=[b[0]-128n,b[0]+128n];for(let n=1;n<=ORD;n++){if(b[n]<0n)bp[0]+=b[n];else bp[1]+=b[n]}return bp;}
function ah(Ca,Ea,ba,a,k){let ta=[I(k-a,500)[0],I(k-a+1,500)[1]],b=M(ba,ep(M(I(27,1000),ta))),out=[];
 for(let i=0;i<2;i++){let m=i+1,Ca_i=Ca[i],Ea_i=Ea[i],box=[];for(let j=-J-2;j<=J+2;j++){let err=ceil(Ea_i,1n<<BigInt(Math.abs(j))),z=Math.abs(j)<=J?Ca_i[j+J]:0n;box.push(M([z-err,z+err],ep(M(I(3*(m*m+9*j*j),1000),ta))))}out.push(box)}
 return {b,C:(i,j)=>out[i][j+J+2],tail:Ea};
}
function actual(cs,b){return {b:bpbox(b),C:(i,j)=>Math.abs(j)<=J?cs[i].box[j+J]:sy(ceil(cs[i].Eout,1n<<BigInt(Math.abs(j)))),tail:cs.map(x=>x.Eout)}}
let cbs=[[I(2118885897011307,100000000000000)[0],I(2118885897011311,100000000000000)[1]],[I(2484928794130384,100000000000000)[0],I(2484928794133890,100000000000000)[1]],[I(3708326497533674,100000000000000)[0],I(3708326760503620,100000000000000)[1]]]; // conservative outward endpoints
let finalSteps=[122,225,425];
function mask(i,j,band){let m=i+1;if(band===0||band===1)return i===0?Math.abs(j)>=2&&Math.abs(j)<=5:Math.abs(j)>=1&&Math.abs(j)<=5;return i===0?Math.abs(j)>=2&&Math.abs(j)<=7:Math.abs(j)>=2&&Math.abs(j)<=6;}
function quart(x,c,U,band,k,heat=false){
 let Q=I(0),b=x.b;
 for(let i=0;i<2;i++){let m=i+1,lam=j=>m*m+9*j*j, C=j=>x.C(i,j);
 let w=j=>{let l=lam(j);if(band>=0&&!mask(i,j,band))return I(0);let q=Div(I(l),A(I(l),heat?cbs[band]:c));if(heat){let delta=[I(finalSteps[band]-k-1,500)[0],I(finalSteps[band]-k,500)[1]];q=M(q,ep(M(I(3*l,1000),delta)))}return q;};
 for(let j=-J;j<=J;j++){if(band>=0&&!mask(i,j,band)&&!mask(i,j+1,band))continue;
 // explicit cuts Λlow<1, Λhi>=40 for every relevant j, j±2 and advector. Hence every external/intermediate in selected terms passes.
 let Fq=M(I(2*m*m),M(Sq(b),A(S(Sq(C(j)),Sq(C(j+1))),S(M(C(j-1),C(j+1)),M(C(j),C(j+2))))));Q=A(Q,M(Fq,S(w(j+1),w(j))))}
 if(band<0){let er=x.tail[i],Hh=up(6n*er*er,D*(1n<<BigInt(2*(J-1)))),Fqt=8n*BigInt(m*m)*Hh;Q=A(Q,sy(Fqt));}}
 return Div(Q,U)
}


let Ubs=[["107945829372359811348226754","107945829372359873421901452"].map(BigInt),["104943457324572267848295046","104943457324646100616042952"].map(BigInt),["97523441089860610888203010","97523445321511848881052896"].map(BigInt)];
let kerCache={};
function exprel(y){let v=I(1),sum=I(1);for(let n=1;n<=20;n++){v=Div(M(v,y),I(n+1));sum=A(sum,v)}return A(sum,sy(2n))}
function kernel(i,j,other,band,k){if(!mask(i,j,band))return I(0);let key=[i,j,other,band,k].join(":");if(kerCache[key])return kerCache[key];let m=i+1,l=m*m+9*j*j,L=m*m+9*other*other,sigma=9+l+L,delta=[I(finalSteps[band]-k-1,500)[0],I(finalSteps[band]-k,500)[1]];
let z=M(I(-3*(sigma-2*l),1000),delta);
let res=Div(M(delta,M(ep(M(I(6*l,1000),delta)),exprel(z))),Ubs[band]);return kerCache[key]=res}
function quartK(x,band,k){let Q=I(0),b=x.b;
for(let i=0;i<2;i++){let m=i+1,C=j=>x.C(i,j);
for(let j=-J;j<=J;j++){if(!mask(i,j,band)&&!mask(i,j+1,band))continue;
let Fq=M(I(2*m*m),M(Sq(b),A(S(Sq(C(j)),Sq(C(j+1))),S(M(C(j-1),C(j+1)),M(C(j),C(j+2))))));Q=A(Q,M(Fq,S(kernel(i,j+1,j,band,k),kernel(i,j,j+1,band,k))))}}
return Q}


function quart2K(x,band,k){let Q=I(0),b=x.b;
for(let i=0;i<2;i++){let m=i+1,C=j=>x.C(i,j);
for(let j=-J;j<=J;j++){if(!mask(i,j,band)&&!mask(i,j+1,band))continue;if(j===-1||j===0)continue;
let poly=S(Sq(C(j)),Sq(C(j+1)));
if(j!==1)poly=A(poly,M(C(j-1),C(j+1)));
if(j!==-2)poly=S(poly,M(C(j),C(j+2)));
let Fq=M(I(2*m*m),M(Sq(b),poly));Q=A(Q,M(Fq,S(kernel(i,j+1,j,band,k),kernel(i,j,j+1,band,k))))}}
return Q}

let init=[[-3,-2,0,-2,1],[-3,0,4,1,1]],C=init.map(r=>Array.from({length:L},(_,j)=>BigInt(r[j-J+2]||0)*D)),E=[0n,0n],boxes=[];
for(let k=0;k<steps;k++){let b=bpoly(k); if([0,117,175,325].includes(k))anchors[k]={C:C.map(x=>x.slice()),E:E.slice(),b:[b[0]-128n,b[0]+128n]};let cs=C.map((r,i)=>center(i+1,r,E[i],b)),r=obs(cs,b);let band=k>=117&&k<122?0:k>=175&&k<225?1:k>=325&&k<425?2:-1;if(band>=0){let acts=actual(cs,b),QH=quart(acts,r.c,r.U,band,k),QHheat=quart(acts,r.c,r.U,band,k,true);r.QH=QH;r.QHheat=QHheat;r.QK=quartK(acts,band,k);r.Q2K=quart2K(acts,band,k);for(let a of [...new Set([0,117,[117,175,325][band]])]){let z=anchors[a],x=ah(z.C,z.E,z.b,a,k),qp=quart(x,r.c,r.U,-1,k),qph=quart(x,r.c,r.U,band,k),qphheat=quart(x,r.c,r.U,band,k,true);r["pure"+a]=qp;r["higher"+a]=S(r.Q,qp);r["pureH"+a]=qph;r["higherH"+a]=S(QH,qph);r["pureHheat"+a]=qphheat;r["higherHheat"+a]=S(QHheat,qphheat);let qpk=quartK(x,band,k);r["pureK"+a]=qpk;r["higherK"+a]=S(r.QK,qpk);let qp2k=quart2K(x,band,k);r["pure2K"+a]=qp2k;r["higher2K"+a]=S(r.Q2K,qp2k);}}
boxes.push({t:k/500,vals:Object.fromEntries(Object.entries(r).map(([k,v])=>[k,v.map(String)])),E:cs.map(x=>String(x.Eout))});C=cs.map(x=>x.next);E=cs.map(x=>x.Eout)}
return {boxes,D:String(D)};
})();
const checks=[[1,"Q2K","0.000695327","0.002045223"],[1,"higher2K0","0.000501607","0.002594277"],[2,"Q2K","0.003955249","0.006179840"],[2,"pure2K0","-0.015193868","-0.014023797"],[2,"higher2K0","0.017979047","0.021373707"],[2,"pure2K117","0.017243170","0.018109673"],[2,"higher2K117","-0.014154423","-0.011063331"]],groups=[[117,122],[175,225],[325,425]],D=BigInt(result.D);
function decimal(x){let s=x.startsWith("-")?-1n:1n;x=x.replace(/^-/,"");let p=x.split(".");return[s*BigInt((p[0]||"0")+(p[1]||"")),10n**BigInt((p[1]||"").length)]}
for(let [i,k,lo,hi] of checks){let [a,b]=groups[i],rows=result.boxes.slice(a,b),l=rows.reduce((s,x)=>s+BigInt(x.vals[k][0]),0n),h=rows.reduce((s,x)=>s+BigInt(x.vals[k][1]),0n),[ln,ld]=decimal(lo),[hn,hd]=decimal(hi);if(!(l*ld>ln*D*500n&&h*hd<hn*D*500n))throw Error([i,k,lo,hi]);}
console.log(JSON.stringify(result));
