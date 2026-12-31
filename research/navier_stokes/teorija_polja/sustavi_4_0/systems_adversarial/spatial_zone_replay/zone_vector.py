# Reuse the same native eigenbasis, marker, and grid definitions; no main side effects.
from pathlib import Path
exec(Path('zone_adjoint.py').read_text().split('A0=trans(uload(start,0))')[0])
# Compose actual centered convective stress flux with a conservative material partition.
def masked_conv(u,c):
 outA=np.zeros_like(u);outB=np.zeros_like(u)
 for l in range(3):
  axl=2-l
  for r in range(3):
   axr=2-r; T=(u[l]+shift(u[l],axr,-1))*(u[r]+shift(u[r],axl,-1))/(4*dx)
   if l==r:mark=shift(c,axl,-1)
   else:mark=.25*(c+shift(c,axl,-1)+shift(c,axr,-1)+shift(shift(c,axl,-1),axr,-1))
   # Boundary contributions: offdiag flux through symmetry walls vanishes.
   if l!=r:
    sl=[slice(None)]*3;sl[axr]=-1;T[tuple(sl)]=0;sl=[slice(None)]*3;sl[axl]=-1;T[tuple(sl)]=0
   for m,out in ((mark,outA),(1-mark,outB)):
    fl=T*m; prev=np.roll(fl,1,axis=axr);sl=[slice(None)]*3;sl[axr]=0
    if l==r:
     # lower normal face u(-1)=0, location cell 0
     prev[tuple(sl)]=u[l][tuple(sl)]**2*(c if out is outA else 1-c)[tuple(sl)]/(4*dx)
    else:prev[tuple(sl)]=0
    out[l]-=fl-prev
  sl=[slice(None)]*3;sl[axl]=-1;outA[l][tuple(sl)]=0;outB[l][tuple(sl)]=0
 return outA,outB
# Leray in exact discrete DST/DCT basis. Normal derivative maps sine to cosine with +k_d.
zz,yy,xx=np.meshgrid(*([np.arange(n)]*3),indexing='ij',sparse=True);kd=[2*np.sin(dx*k/2)/dx for k in (xx,yy,zz)];qd=sum(k*k for k in kd);safe=np.where(qd>0,qd,1)
sel=[]
for i in range(3):
 sl=[slice(None)]*3;sl[2-i]=slice(1,n);sel.append(tuple(sl))
def project(F):
 a=trans(F);A=np.zeros((3,n,n,n))
 for i in range(3):A[i][sel[i]]=a[i]
 d=sum(kd[i]*A[i] for i in range(3))/safe
 return [(A[i]-kd[i]*d)[sel[i]]*masks[i] for i in range(3)]
A0=trans(uload(start,0));Ae=trans(uload(end,0));dts=[ts[k+1]-ts[k] for k in range(start,end)];prod=[np.ones_like(q) for q in Q];fa=[np.zeros_like(q) for q in Q];fb=[np.zeros_like(q) for q in Q]
c,checkZ,init_share=init_marker(uload(start,0));mass=float(c.mean());minc=1;maxc=0;masserr=0
for ki,k in enumerate(range(start,end)):
 dt=dts[ki];a=[1-nu*q*dt for q in Q];R=[heat_pol(q,dt) for q in Q];prod=[p*r for p,r in zip(prod,R)];fa=[v*r for v,r in zip(fa,R)];fb=[v*r for v,r in zip(fb,R)]
 u0=uload(k,0);u1=uload(k,1);u2=uload(k,2);c1=c+dt*label_rhs(c,u0);c2=.75*c+.25*(c1+dt*label_rhs(c1,u1));c3=(c+2*(c2+dt*label_rhs(c2,u2)))/3
 for cc in (c,c1,c2,c3):masserr=max(masserr,abs(float(cc.mean())-mass));minc=min(minc,float(cc.min()));maxc=max(maxc,float(cc.max()))
 for u,cc,factor in ((u0,c,[v*v*dt/6 for v in a]),(u1,c1,[v*dt/6 for v in a]),(u2,c2,[np.full_like(v,2*dt/3) for v in a])):
  x,y=masked_conv(u,cc);pa=project(x);pb=project(y);fa=[f+z*w for f,z,w in zip(fa,pa,factor)];fb=[f+z*w for f,z,w in zip(fb,pb,factor)]
 c=c3
 if (k+1)%32==0:print('step',N,method,k+1,flush=True)
old=[prod[i]*A0[i]*masks[i] for i in range(3)];aend=[Ae[i]*masks[i] for i in range(3)];f=[aend[i]-old[i] for i in range(3)];Z=lambda a:sum(float(np.sum(q*v*v)) for q,v in zip(Q,a))/(2*n**3);inner=lambda a,b:sum(float(np.sum(q*v*w)) for q,v,w in zip(Q,a,b))/n**3
err=Z([f[i]-fa[i]-fb[i] for i in range(3)]);ZA=Z(fa);ZB=Z(fb);AB=inner(fa,fb);OA=inner(old,fa);OB=inner(old,fb)
res=dict(N=N,method=method,cut=cut,t0=ts[start],t1=ts[end],oldZ=Z(old),freshZ=Z(f),finalZ=Z(aend),ZA=ZA,ZB=ZB,AB=AB,oldA=OA,oldB=OB,freshSquareA=ZA+.5*AB,freshSquareB=ZB+.5*AB,closure_Z=ZA+ZB+AB-Z(f),closure_grad_L2_rel=float(np.sqrt(err/max(Z(f),1e-300))),label_mass_error=masserr,label_min=minc,label_max=maxc)
Path(f'vector_{N}_{method}.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
