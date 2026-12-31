
function full3D(N,eps,dt,T=.5,nu=1){
 const n=2*N+1,sz=n**3,idx=(x,y,z)=>((x+N)*n+y+N)*n+z+N,valid=(x,y,z)=>Math.abs(x)<=N&&Math.abs(y)<=N&&Math.abs(z)<=N;
 let ix=[],iy=[],iz=[],kx=[],ky=[],kz=[],k2=[];for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)for(let z=-N;z<=N;z++){ix.push(x);iy.push(y);iz.push(z);kx.push(eps*x);ky.push(y);kz.push(z);k2.push((eps*x)**2+y*y+z*z);}
 let ps=[],qs=[],rs=[];for(let i=0;i<sz;i++)for(let j=0;j<sz;j++){let x=ix[i]+ix[j],y=iy[i]+iy[j],z=iz[i]+iz[j];if(valid(x,y,z)) {ps.push(i);qs.push(j);rs.push(idx(x,y,z));}}ps=Int32Array.from(ps);qs=Int32Array.from(qs);rs=Int32Array.from(rs);
 let a=new Float64Array(3*sz),amp=eps**.25;
 // Psi2=cos(x1slow)*cos(x2)*cos(x3), Psi3=cos(x1slow+x2)*cos(x3)
 for(let x of [-1,1])for(let y of [-1,1])for(let z of [-1,1]){let i=idx(x,y,z),P2=1/8,P3=x===y?1/4:0;a[3*i]=amp*(y*P2+z*P3);a[3*i+1]=-amp*eps*x*P2;a[3*i+2]=-amp*eps*x*P3}
 let a0=a.slice(),convtmp=new Float64Array(a.length);
 function conv(u,v,out){out.fill(0);for(let h=0;h<ps.length;h++){let p=ps[h],q=qs[h],r=rs[h],c=-(u[3*p]*kx[q]+u[3*p+1]*ky[q]+u[3*p+2]*kz[q]);out[3*r]+=c*v[3*q];out[3*r+1]+=c*v[3*q+1];out[3*r+2]+=c*v[3*q+2]}}
 function rhs(u,out,b){conv(u,u,convtmp);for(let i=0;i<sz;i++){let c0=convtmp[3*i],c1=convtmp[3*i+1],c2=convtmp[3*i+2],c=k2[i]?(kx[i]*c0+ky[i]*c1+kz[i]*c2)/k2[i]:0;out[3*i]=-nu*k2[i]*u[3*i]-c0+kx[i]*c;out[3*i+1]=-nu*k2[i]*u[3*i+1]-c1+ky[i]*c;out[3*i+2]=-nu*k2[i]*u[3*i+2]-c2+kz[i]*c;if(b){b[3*i]=-kx[i]*c;b[3*i+1]=-ky[i]*c;b[3*i+2]=-kz[i]*c}}}
 const M=4*N+1,Ng=M**3,sint=new Float64Array(Ng*sz);let L=0;for(let x=0;x<M;x++)for(let y=0;y<M;y++)for(let z=0;z<M;z++){for(let k=0;k<sz;k++)sint[L*sz+k]=Math.sin(2*Math.PI*(ix[k]*x+iy[k]*y+iz[k]*z)/M);L++;}
 let rows=[];function obs(t){
 let ut=new Float64Array(a.length),b=new Float64Array(a.length),bt=new Float64Array(a.length),c1=new Float64Array(a.length),c2=new Float64Array(a.length),ab=new Float64Array(a.length);rhs(a,ut,b);conv(ut,a,c1);conv(a,ut,c2);conv(a,b,ab);
 let E=0,Z=0,p2=0,b2=0,l2=0,w2=0,div=0,er=0,tail=0;for(let i=0;i<sz;i++){let t0=c1[3*i]+c2[3*i],t1=c1[3*i+1]+c2[3*i+1],t2=c1[3*i+2]+c2[3*i+2],c=k2[i]?(kx[i]*t0+ky[i]*t1+kz[i]*t2)/k2[i]:0;bt[3*i]=-kx[i]*c;bt[3*i+1]=-ky[i]*c;bt[3*i+2]=-kz[i]*c;let aa=0,dk=0;for(let j=0;j<3;j++){let z=3*i+j;aa+=a[z]**2;er+=a[z]*ut[z];b2+=b[z]**2;l2+=(bt[z]+ab[z]+nu*k2[i]*b[z])**2;w2+=(a[z]-a0[z]*Math.exp(-nu*k2[i]*t))**2;}E+=aa/2;Z+=k2[i]*aa/2;div+=(kx[i]*a[3*i]+ky[i]*a[3*i+1]+kz[i]*a[3*i+2])**2;if(k2[i])p2+=((kx[i]*b[3*i]+ky[i]*b[3*i+1]+kz[i]*b[3*i+2])/k2[i])**2;if(Math.max(Math.abs(ix[i]),Math.abs(iy[i]),Math.abs(iz[i]))===N)tail+=aa;}
 let J=0,Jp=0,L4=0;for(let i=0;i<Ng;i++){let u0=0,u1=0,u2=0,b0=0,b1=0,b2v=0,d0=0,d1=0,d2=0,h0=0,h1=0,h2=0;let start=i*sz;for(let k=0;k<sz;k++){let s=-sint[start+k],z=3*k;u0+=a[z]*s;u1+=a[z+1]*s;u2+=a[z+2]*s;b0+=b[z]*s;b1+=b[z+1]*s;b2v+=b[z+2]*s;d0+=ut[z]*s;d1+=ut[z+1]*s;d2+=ut[z+2]*s;h0+=bt[z]*s;h1+=bt[z+1]*s;h2+=bt[z+2]*s;}let uu=u0*u0+u1*u1+u2*u2,ub=u0*b0+u1*b1+u2*b2v,ud=u0*d0+u1*d1+u2*d2;J-=uu*ub;Jp-=2*ud*ub+uu*(d0*b0+d1*b1+d2*b2v+u0*h0+u1*h1+u2*h2);L4+=uu*uu/4}
 return{t,E,Z,p:Math.sqrt(p2),b:Math.sqrt(b2),Lb:Math.sqrt(l2),w:Math.sqrt(w2),bNormalized:Math.sqrt(b2)/(amp*amp*eps),LbNormalized:Math.sqrt(l2)/(amp*amp*eps),wNormalized:Math.sqrt(w2)/(amp*amp*eps),J4:J/Ng,J4prime:Jp/Ng,L4:L4/Ng,div:Math.sqrt(div),energyResidual:er+2*nu*Z,outerTail:tail}
 }
 let k1=new Float64Array(a.length),k2a=new Float64Array(a.length),k3=new Float64Array(a.length),k4=new Float64Array(a.length),tmp=new Float64Array(a.length);
 const ns=Math.round(T/dt),sample=Math.round(.1/dt);for(let step=0;step<=ns;step++){let t=step*dt;if(step%sample===0||step===ns)rows.push(obs(t));if(step===ns)break;rhs(a,k1);for(let i=0;i<a.length;i++)tmp[i]=a[i]+dt*k1[i]/2;rhs(tmp,k2a);for(let i=0;i<a.length;i++)tmp[i]=a[i]+dt*k2a[i]/2;rhs(tmp,k3);for(let i=0;i<a.length;i++)tmp[i]=a[i]+dt*k3[i];rhs(tmp,k4);for(let i=0;i<a.length;i++)a[i]+=dt*(k1[i]+2*k2a[i]+2*k3[i]+k4[i])/6;}
 return{N,eps,dt,T,amp,rows}
}

function exactInitial(en,ed){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sum=a=>a.reduce(add,R(0)),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),scale=(a,c)=>a.map(x=>mul(x,c)),vadd=(a,b)=>a.map((x,i)=>add(x,b[i]));
 const eps=R(en,ed),key=(a,b,c)=>a+","+b+","+c,parse=k=>k.split(",").map(Number),zero=()=>[R(0),R(0),R(0)],ztest=v=>v.every(x=>x[0]===0n);
 const wave=k=>{let [x,y,z]=parse(k);return[mul(R(x),eps),R(y),R(z)]};const msum=(k,l)=>{let a=parse(k),b=parse(l);return key(a[0]+b[0],a[1]+b[1],a[2]+b[2])};
 function put(m,k,v){let a=vadd(m.get(k)||zero(),v);if(!ztest(a))m.set(k,a);else m.delete(k)}
 function sPut(m,k,v){let a=add(m.get(k)||R(0),v);if(a[0])m.set(k,a);else m.delete(k)}
 let u=new Map();for(let x of [-1,1])for(let y of [-1,1])for(let z of [-1,1]){let P2=R(1,8),P3=x===y?R(1,4):R(0);put(u,key(x,y,z),[add(mul(R(y),P2),mul(R(z),P3)),neg(mul(mul(eps,R(x)),P2)),neg(mul(mul(eps,R(x)),P3))]);}
 // vectors are purely imaginary, real coefficient arrays; (u dot grad)v coefficient is -dot(a,k) b.
 function conv(u,v){let m=new Map();for(let [k,a]of u)for(let [l,b]of v)put(m,msum(k,l),scale(b,neg(dot(a,wave(l)))));return m}
 function projectC(c,kind){let m=new Map();for(let[k,a]of c){let w=wave(k),ww=dot(w,w),q=ww[0]?scale(w,div(dot(a,w),ww)):zero();put(m,k,kind==="b"?scale(q,R(-1)):vadd(scale(a,R(-1)),q));}return m}
 function addMaps(a,b){let m=new Map(a);for(let[k,v]of b)put(m,k,v);return m}
 function scalarDot(u,v){let m=new Map();for(let[k,a]of u)for(let[l,b]of v)sPut(m,msum(k,l),neg(dot(a,b)));return m}
 function sv(s,v){let m=new Map();for(let[k,a]of s)for(let[l,b]of v)put(m,msum(k,l),scale(b,a));return m}
 function inner(a,b){let s=R(0);for(let[k,v]of a)if(b.has(k))s=add(s,dot(v,b.get(k)));return s}
 let c=conv(u,u),b=projectC(c,"b"),ut=projectC(c,"u"),bt=projectC(addMaps(conv(ut,u),conv(u,ut)),"b");
 let uu=scalarDot(u,u),uut=scalarDot(u,ut),q=sv(uu,u),qd=addMaps(sv(uu,ut),sv(new Map([...uut].map(([k,v])=>[k,mul(R(2),v)])),u));
 let J=neg(inner(q,b)),Jp=neg(add(inner(qd,b),inner(q,bt)));
 const repr=x=>({num:x[0].toString(),den:x[1].toString(),approx:Number(x[0])/Number(x[1])});
 return {eps:Number(en)/Number(ed),J:repr(J),JprimeUnitAmplitude:repr(Jp),JprimeWithAmplitude:repr(Jp).approx*(Number(en)/Number(ed))**1.5,modes:{u:u.size,b:b.size,ut:ut.size,bt:bt.size,q:q.size,qd:qd.size}}
}
const mode=process.argv[2]||'exact';if(mode==='exact'){console.log(JSON.stringify([2,4,8,16].map(d=>exactInitial(1,d)),null,2))}else if(mode==='interval'){let den=2**20,lo=den/4,hi=den/2;for(let i=0;i<18;i++){let mid=Math.floor((lo+hi)/2);if(mid===lo||mid===hi)break;let r=exactInitial(mid,den);if(r.JprimeUnitAmplitude.num[0]!=='-')lo=mid;else hi=mid;}console.log(JSON.stringify({lo:lo/den,hi:hi/den,loNumerator:lo,hiNumerator:hi,den,signs:[exactInitial(lo,den).JprimeUnitAmplitude,exactInitial(hi,den).JprimeUnitAmplitude]},null,2));}else console.log(JSON.stringify([2,3].flatMap(n=>[.5,.25,.125,.0625].map(e=>full3D(n,e,n===2?.01:.005))),null,2));
