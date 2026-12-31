# Actual full material channel matrix and pressure flux; same archived path.
from pathlib import Path
# zone_vector helper uses argv[1:3] and fixed native cut.
exec(Path('zone_vector.py').read_text().split('A0=trans(uload(start,0));Ae=trans')[0])
stride=int(sys.argv[3]) if len(sys.argv)>3 else 2
# Exact global MAC gradient bilinear, assigned at gradient locations to surrounding centers.
def dprod(U,V):
 out=np.zeros((n,n,n))
 for l in range(3):
  axl=2-l
  for r in range(3):
   axr=2-r; fl=(shift(U[l],axr,-1)-U[l])*(shift(V[l],axr,-1)-V[l])/(dx*dx)
   if l==r:
    sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0;out+=np.roll(fl,1,axis=axl);sl[axl]=0;out[tuple(sl)]+=U[l][tuple(sl)]*V[l][tuple(sl)]/(dx*dx)
   else:
    sl=[slice(None)]*3;sl[axr]=-1;fl[tuple(sl)]=0;sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0
    out+=.25*(fl+np.roll(fl,1,axis=axl)+np.roll(fl,1,axis=axr)+np.roll(np.roll(fl,1,axis=axl),1,axis=axr))
 return out

def split_mean(q,c):return [float(np.mean(c*q)),float(np.mean((1-c)*q))]
def pressure_at(k):
 if k<end:return pload(k,0)
 return np.fromfile(f'snap/p_{N}_2_{k//2}.f64','<f8').reshape(n,n,n)
# pressure power via discrete product rule; inward/outward equal for the instantaneous fixed marker.
def flux_pressure(u,p,c):
 plus=minus=pin=pout=0.
 for l in range(3):
  ax=2-l;phi=u[l]*(shift(c,ax,-1)-c)/dx; pf=.5*(p+shift(p,ax,-1));plus+=float(np.maximum(phi,0).mean());minus+=float(np.maximum(-phi,0).mean());pin+=float((pf*np.maximum(phi,0)).mean());pout+=float((pf*np.maximum(-phi,0)).mean())
 return plus,minus,pin,pout
# Local stretching of centered finite-difference reconstructed full field (diagnostic, not native enstrophy identity).
def stretch(u):
 center=[]
 for l in range(3):
  ax=2-l;prev=np.roll(u[l],1,axis=ax);sl=[slice(None)]*3;sl[ax]=0;prev[tuple(sl)]=0;center.append(.5*(u[l]+prev))
 grad=np.empty((3,3,n,n,n))
 for l in range(3):
  for r in range(3):
   ax=2-r;a=center[l];up=shift(a,ax,-1);lo=shift(a,ax,1)
   if l==r:
    sl=[slice(None)]*3;sl[ax]=-1;up[tuple(sl)]=-a[tuple(sl)];sl[ax]=0;lo[tuple(sl)]=-a[tuple(sl)]
   grad[l,r]=(up-lo)/(2*dx)
 w=np.stack([grad[2,1]-grad[1,2],grad[0,2]-grad[2,0],grad[1,0]-grad[0,1]])
 S=.5*(grad+grad.swapaxes(0,1));return np.einsum('i...,ij...,j...->...',w,S,w,optimize=True)

def obs(k,u,c):
 p=pressure_at(k);x,y=masked_conv(u,c);Nraw=x+y
 gradp=np.stack([-(shift(p,2-l,-1)-p)/dx for l in range(3)]);F=Nraw+gradp
 fa=np.zeros_like(F);fb=np.zeros_like(F);pa=np.zeros_like(F)
 for l in range(3):
  cf=.5*(c+shift(c,2-l,-1));fa[l]=cf*F[l];fb[l]=(1-cf)*F[l];pa[l]=cf*gradp[l]
 AH=trans(u);AH=[a*m for a,m in zip(AH,masks)];FA=project(fa);FB=project(fb);PA=project(pa)
 uh=inv(AH);fah=inv(FA);fbh=inv(FB);pah=inv(PA);Lu=inv([q*a for q,a in zip(Q,AH)]);gradZ=.5*dprod(uh,uh)
 C_A=split_mean(dprod(uh,fah),c);C_B=split_mean(dprod(uh,fbh),c);P_A=split_mean(dprod(uh,pah),c);P_B=[-v for v in P_A]
 visc=split_mean(-nu*dprod(uh,Lu),c);chi_rate=float(np.mean(label_rhs(c,u)*gradZ));Y_A=C_A[0]+C_B[0]+visc[0]+chi_rate;Y_B=C_A[1]+C_B[1]+visc[1]-chi_rate
 trueZ=sum(float(np.sum(q*a*a)) for q,a in zip(Q,AH))/(2*n**3);trueY=sum(float(np.sum(q*a*(f+g-nu*q*a))) for q,a,f,g in zip(Q,AH,FA,FB))/n**3
 press=split_mean(pressure(p,u),c);plus,minus,pin,pout=flux_pressure(u,p,c);strn=split_mean(stretch(u),c)
 # If actual native RHS is stored at one of three independently byte-matched knots, check against it.
 native=None
 if k in (start,mid,end):
  G=trans(np.fromfile(f'parcel/g_{N}_{k}.f64','<f8').reshape(3,n,n,n));native=sum(float(np.sum(q*a*g)) for q,a,g in zip(Q,AH,G))/n**3
  assert abs(native-trueY)<1e-10,(k,native,trueY)
 return dict(k=k,t=ts[k],Z_H=trueZ,Y_H=trueY,Z_zone=split_mean(gradZ,c),channel=[[C_A[0],C_B[0]],[C_A[1],C_B[1]]],pressure_channel=[[P_A[0],P_B[0]],[P_A[1],P_B[1]]],visc_zone=visc,label_flux=chi_rate,material_rate=[Y_A,Y_B],kinetic_pressure=press,inward_flux=plus,outward_flux=minus,p_in=pin/plus if plus>0 else 0,p_out=pout/minus if minus>0 else 0,pressure_flux=pin-pout,stretch=strn,native_Y=native,
  checks=dict(Z=abs(float(gradZ.mean())-trueZ),Y=abs(Y_A+Y_B-trueY),pressure_total=abs(sum(press)),pressure_flux=abs(press[0]-(pin-pout)),volume_flux=abs(plus-minus)))
c,checkZ,init_share=init_marker(uload(start,0));mass=float(c.mean());minc=1;maxc=0;masserr=0;rows=[]
for k in range(start,end):
 u0=uload(k,0)
 if (k-start)%stride==0:rows.append(obs(k,u0,c))
 dt=ts[k+1]-ts[k];u1=uload(k,1);u2=uload(k,2);c1=c+dt*label_rhs(c,u0);c2=.75*c+.25*(c1+dt*label_rhs(c1,u1));c3=(c+2*(c2+dt*label_rhs(c2,u2)))/3
 for cc in (c,c1,c2,c3):masserr=max(masserr,abs(float(cc.mean())-mass));minc=min(minc,float(cc.min()));maxc=max(maxc,float(cc.max()))
 c=c3
 if (k+1)%32==0:print('step',N,method,stride,k+1,flush=True)
rows.append(obs(end,uload(end,0),c))
# All sign events on fixed sampled time schedule; no retrospective selection. Use threshold fixed at 1e-9.
series={'kinetic_pressure_B':lambda r:r['kinetic_pressure'][1],'channel_A_to_B':lambda r:r['channel'][1][0],'channel_B_to_A':lambda r:r['channel'][0][1],'pressure_A_to_B':lambda r:r['pressure_channel'][1][0],'pressure_B_to_A':lambda r:r['pressure_channel'][0][1],'stretch_A':lambda r:r['stretch'][0],'stretch_B':lambda r:r['stretch'][1],'material_A':lambda r:r['material_rate'][0],'material_B':lambda r:r['material_rate'][1],'Y_H':lambda r:r['Y_H']}
events={}
for name,fn in series.items():
 ev=[];prior=None
 for r in rows:
  v=float(fn(r));sg=1 if v>1e-9 else -1 if v<-1e-9 else 0
  if sg==0:continue
  if prior and sg!=prior[0]:ev.append(dict(direction='-+' if sg>0 else '+-',lo=prior[1],hi=r['t'],left=prior[2],right=v))
  prior=(sg,r['t'],v)
 events[name]=ev
res=dict(N=N,method=method,stride=stride,cut=cut,t0=ts[start],t1=ts[end],label_mass=mass,label_initial_Z_share=init_share,label_mass_error=masserr,label_min=minc,label_max=maxc,checks={k:max(r['checks'][k] for r in rows) for k in rows[0]['checks']},events=events,rows=rows)
Path(f'channels_{N}_{method}_{stride}.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items() if k!='rows'},flush=True)
