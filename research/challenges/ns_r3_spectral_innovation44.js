function innovation44(){
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n), sub=(a,b)=>a.map((x,i)=>x-b[i]), mul=(a,k)=>a.map(x=>x*k);
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 const chk=(b,m)=>{if(!b)throw Error(m)};
 let gram=0,square=0,helicity=0,cauchy=0,positive=0,negative=0,skipped=0;
 for(let i=1;i<=1024;i++){
   const v=k=>[0,1,2].map(j=>BigInt((i*(j+2)*(k+3)+j*j*(k+1)+7*k+13*j)%31-15));
   const u=v(1),w=v(2),z=v(3),U=dot(u,u),Y=dot(w,w),H=dot(u,w),delta=U*Y-H*H;
   if(U===0n||delta===0n){skipped++;continue;}
   const bn=sub(mul(u,Y-dot(u,z)),mul(z,-U));
   const n0=cross(u,w),p0=dot(n0,bn),nu=BigInt(i%7+1);
   const n=mul(n0, p0<0n?-100000n:100000n);
   const Jb=dot(w,bn),K=Jb-H*Y,rn=sub(mul(sub(bn,mul(u,Y)),delta),mul(sub(mul(w,U),mul(u,H)),K));
   const Dnum=dot(bn,bn),Vnum=dot(rn,rn),D0num=U*delta*delta*Y*Y+U*delta*K*K;
   chk(dot(u,bn)===U*Y&&dot(u,rn)===0n&&dot(w,rn)===0n&&Dnum*delta*delta===D0num+Vnum,"orthogonal decomposition");gram++;
   const N2=dot(n,n),Pnum=dot(n,bn),Fnum=Pnum*U-nu*Dnum;
   chk(dot(n,u)===0n&&dot(n,w)===0n&&dot(n,rn)===delta*Pnum,"nonlinear orthogonality");
   const mismatch=sub(mul(rn,2n*nu),mul(n,U*delta));
   chk(4n*nu*delta*delta*Fnum===N2*U*U*delta*delta-4n*nu*nu*D0num-dot(mismatch,mismatch),"square completion");square++;
   // beta' numerator over U^2 equals -2nu K; sigma^2 = delta/U^2.
   const betap=-2n*nu*K;
   chk(betap*betap*U*delta===4n*nu*nu*(D0num-U*delta*delta*Y*Y),"helicity drift normalization");helicity++;
   chk(Pnum*Pnum*delta*delta<=N2*Vnum,"Cauchy");cauchy++;
   if(Fnum>0n){positive++;chk(N2*U*U*delta*delta>4n*nu*nu*D0num,"feeding threshold");}
   if(p0!==0n){const reversed=-Pnum*U-nu*Dnum;chk(reversed<0n,"reversal");negative++;}
 }
 return {gram,square,helicity,cauchy,positive_feeding_abstract:positive,reversed_feeding_controls:negative,skipped_degenerate:skipped,scope:"finite-dimensional integer algebra; not PDE realizability",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(innovation44()));
