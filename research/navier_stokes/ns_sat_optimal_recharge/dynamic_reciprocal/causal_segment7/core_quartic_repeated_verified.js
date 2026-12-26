// Node >= 18, exact BigInt replay. No external packages.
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
return {U,Z,g,net,T,Q,Tp,Sp:Div(Sp,U)}}
let init=[[-3,-2,0,-2,1],[-3,0,4,1,1]],C=init.map(r=>Array.from({length:L},(_,j)=>BigInt(r[j-J+2]||0)*D)),E=[0n,0n],boxes=[];
for(let k=0;k<steps;k++){let b=bpoly(k),cs=C.map((r,i)=>center(i+1,r,E[i],b)),r=obs(cs,b);boxes.push({t:k/500,vals:Object.fromEntries(Object.entries(r).map(([k,v])=>[k,v.map(String)])),E:cs.map(x=>String(x.Eout))});C=cs.map(x=>x.next);E=cs.map(x=>x.Eout)}
return {boxes,D:String(D)};
})();
const thresholds=[[0,60,"Z","<","1873.905"],[60,470,"g",">",".03599"],[117,122,"Z",">","1875.64"],[117,122,"Q",">",".05210"],[117,122,"Tp",">",".01592"],[117,122,"Sp",">",".00785"],[117,122,"net",">",".46708"],[117,122,"T",">",".06353"],[175,225,"Q","<","-.04632"],[175,225,"Tp","<","-.05331"],[175,225,"Sp","<","-.06316"],[175,225,"net",">",".37575"],[325,425,"Q",">",".04537"],[325,425,"Tp",">",".05085"],[325,425,"Sp",">",".04147"],[325,425,"net",">",".05869"],[325,425,"T",">",".05177"]];
function decimal(x){let s=x.startsWith("-")?-1n:1n;x=x.replace(/^-/,"");let p=x.split(".");return[s*BigInt((p[0]||"0")+(p[1]||"")),10n**BigInt((p[1]||"").length)]}
for(let [a,b,k,op,limit] of thresholds){let [n,d]=decimal(limit),D=BigInt(result.D),ok=result.boxes.slice(a,b).every(z=>op===">"?BigInt(z.vals[k][0])*d>n*D:BigInt(z.vals[k][1])*d<n*D);if(!ok)throw Error([a,b,k,op,limit]);}
console.log(JSON.stringify(result));
