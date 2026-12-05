function vortexLock01(){
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
 const add=(a,b)=>a.map((x,i)=>x+b[i]);
 const mul=(a,k)=>a.map(x=>x*k);
 const matvec=(A,v)=>A.map(row=>dot(row,v));
 const transpose=A=>A[0].map((_,i)=>A.map(r=>r[i]));
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 let head=0,laplace=0,barrier=0,spherical=0,negative=0;
 let L=1n;for(let i=1n;i<=40n;i++)L*=i;const den=L*L;
 for(let i=1;i<=1024;i++){
   const v=k=>[0,1,2].map(j=>BigInt((i*(j+2)*(k+3)+j*j*(k+1)+7*k+13*j)%31-15));
   const u=v(1),y=v(2),gp=v(3),lapU=v(4),nu=BigInt(i%7+1),A=[v(5),v(6),v(7)];A[2][2]=-A[0][0]-A[1][1];
   const W=add(mul(u,2n),y),gradH2=add(add(mul(gp,2n),matvec(transpose(A),W)),u);
   const Us2=add(add(add(mul(u,-1n),mul(matvec(A,W),-1n)),mul(gp,-2n)),mul(lapU,2n*nu));
   const omega=[A[2][1]-A[1][2],A[0][2]-A[2][0],A[1][0]-A[0][1]];
   const J2=A.map((row,j)=>row.map((x,k)=>2n*x+(j===k?1n:0n)));
   const frob=J2.reduce((s,row)=>s+dot(row,row),0n),tr2=J2.reduce((s,row,j)=>s+dot(row,transpose(J2)[j]),0n);
   assert(frob-tr2===4n*dot(omega,omega),"shifted Laplacian");laplace++;
   const lapH4=2n*dot(W,lapU)+frob-tr2;
   assert(dot(W,Us2)+dot(W,gradH2)===nu*(lapH4-4n*dot(omega,omega)),"dynamic head identity");head++;
   const M=BigInt(i%51),k=M*M+1n,d=BigInt(i%19+1),r=BigInt((i*17)%137);
   const b=6n*nu*d*d+4n*nu*k*r*r-2n*M*r*d;
   assert(4n*nu*k*(b-3n*nu*d*d)===(4n*nu*k*r-M*d)**2n+(12n*nu*nu*k-M*M)*d*d,"comparison square");
   assert(b>=3n*nu*d*d,"comparison positivity");barrier++;
   const m=BigInt(i%15+1),n=BigInt((i*11)%15+1),a=BigInt(i%13+1),c=BigInt(i%17+1);
   const aa=[[m,a],[m+2n,-a]],cc=[[n,c],[n+2n,-c]];
   const intR=terms=>terms.reduce((s,[j,x])=>s+x*den/(j+2n),0n);
   const intP=-intR(aa)+[...aa.map(([j,x])=>[j,2n*x]),...cc.map(([j,x])=>[j,-x])].reduce((s,[j,x])=>s+x*(den/(2n*j)-den/(j*(j+2n))),0n);
   assert(2n*intP===-intR(cc),"weighted pressure");assert(2n*(intP+(intR(aa)+intR(cc))/2n)===intR(aa),"weighted head");spherical++;
 }
 assert(6n+4n*25n*25n-2n*100n*25n<0n,"reject undersized exponential curvature");negative++;
 return {head,laplace,barrier,spherical,negative,scope:"exact integer fixtures for pointwise and radial algebra, not PDE trajectories",native_CORE:"NOT_RUN",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(vortexLock01()));
