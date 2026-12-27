"""Read-only, same accepted low rank3 fields. Full dealiased pressure from velocity.
Direct ENSTROPHY-record high sector, not critical-product record. Non-smooth masks grid quadrature.
No evolution. Spatial mean coefficients on (2π)^3.
"""
import numpy as np, scipy.fft as fft, zipfile,io,json,hashlib,sys,resource,math
P=sys.argv[2] if len(sys.argv)>2 else 'n192_artifact_audit/17764305825.zip';LANE='low-primary'
STATES={
 '.10':('source_anchor.npz','b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f',256),
 '.11':('segment_00_accepted.npz','c4044b4f24b3102588c094886e6064f4397c41dafc7b44b6c1d13a959092e2df',360),
}
def cr(a,b,i):
 j=(i+1)%3;k=(i+2)%3
 return a[j]*b[k]-a[k]*b[j]
def dot(a,b):
 d=a[0]*b[0];d+=a[1]*b[1];d+=a[2]*b[2];return d
def read(tag):
 name,sha,m=STATES[tag]
 with zipfile.ZipFile(P) as z:
  ck=z.read(LANE+'/'+name);assert hashlib.sha256(ck).hexdigest()==sha
  with np.load(io.BytesIO(ck),allow_pickle=False) as a:
   h=a['u'];nu=float(a['nu']);n=int(a['n']);K=int(a['cut']);t=float(a['t']);E0=float(a['E0'])
  rows=list(__import__('csv').DictReader(io.StringIO(z.read(LANE+'/segment_00.csv').decode())))
  row=next(r for r in rows if abs(float(r['t'])-t)<1e-12)
 del ck
 E=float(row['E']);Z=float(row['Z']);H=float(row['H']);N=Z;Llog=math.log(Z/966.);gamma=nu*Z/E;mean=Z/(2*E);ell=2*nu**2*N/E;d0=nu*Z**2/(2*E)
 def embed(u):
  q=np.zeros((m,m,m//2+1),complex)
  for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
    q[X,Y,:K+1]=u[x,y,:K+1]
  return q
 k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round()
 ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];k2=sum(x*x for x in ks)
 assert m>4*K
 def inv(x):return fft.irfftn(x,s=(m,)*3,norm='forward',workers=1)
 def fw(x):return fft.rfftn(x,norm='forward',workers=1)
 uh=[embed(x) for x in h];del h
 u=[inv(x) for x in uh];om=[inv(1j*cr(ks,uh,i)) for i in range(3)]
 c=[inv((k2-mean)*x) for x in uh];del uh
 result={str(f):dict(factor=f,a=f*nu/E0,ell_a=ell+4*nu*f*nu/E0*N*(1+Llog),term=0.,removed_mismatch=0.,SB=0.,SC=0.,B_vol=0.,C_vol=0.,B_r2=0.,C_r2=0.,eta_pressure_C=0.,chi_pressure_B=0.) for f in [16,256]}
 original_mismatch=original_B_r2=directH=Echeck=Zcheck=0.
 for i in range(0,m,8):
  s=slice(i,min(i+8,m));us=[x[s] for x in u];os=[x[s] for x in om];cs=[x[s] for x in c]
  U2=dot(us,us);rr=dot(os,os);gdot=dot(us,os);L=[cr(us,os,j) for j in range(3)];L2=dot(L,L)
  gb=[cs[j]-L[j]/(2*nu) for j in range(3)];g2=dot(gb,gb)
  B=L2>ell*rr
  base=dot(cs,L)-nu*dot(cs,cs)
  original_mismatch+=nu*float(np.sum(g2,where=B))/m**3
  original_B_r2+=float(np.sum(rr,where=B))/m**3
  directH+=float(np.sum(base))/m**3-d0*(min(8,m-i)/m)
  Echeck+=float(np.sum(U2))/(2*m**3);Zcheck+=float(np.sum(rr))/m**3
  for x in result.values():
   chi=L2-x['ell_a']*rr;eta=(U2-x['ell_a'])*rr;Ba=chi>0;Ca=eta>0;R=B&~Ba
   x['term']+=float(np.sum(base-x['ell_a']*rr/(4*nu),where=Ba))/m**3
   x['removed_mismatch']+=nu*float(np.sum(g2,where=R))/m**3
   x['SB']+=float(np.sum(chi,where=Ba))/m**3/N**2
   x['SC']+=float(np.sum(eta,where=Ca))/m**3/N**2
   x['B_vol']+=float(np.sum(Ba))/m**3;x['C_vol']+=float(np.sum(Ca))/m**3
   x['B_r2']+=float(np.sum(rr,where=Ba))/m**3;x['C_r2']+=float(np.sum(rr,where=Ca))/m**3
 del c,cs,gb,g2,base,L,L2,rr,U2,gdot
 assert abs(Echeck-E)<1e-8*E and abs(Zcheck-Z)<1e-8*Z and abs(directH-H)<1e-7*abs(H)
 for x in result.values():
  x['h_actual']=max(H/Z**2-x['a']*(1+Llog),0.)
  x['h_upper_expanded']=(x['term']-x['removed_mismatch'])/Z**2
  x['h_upper_subtractive']=x['SB']/(4*nu)-original_mismatch/Z**2
  x['h_upper_difference']=x['h_upper_expanded']-x['h_upper_subtractive']
  x['action_actual']=Z*(H/Z**2)*x['h_actual'];x['action_upper']=Z*(H/Z**2)*max(x['h_upper_expanded'],0.)
 # Full pressure, independently constructed from quadratic Lamb field (no tensor prescription).
 kl=np.zeros(k2.shape,complex)
 for j in range(3):
  li=cr(u,om,j);lh=fw(li);del li
  kl+=ks[j]*lh;del lh
 np.divide(kl,k2,out=kl,where=k2>0);kl[0,0,0]=0
 p=-1j*kl;del kl
 U2full=dot(u,u);p-=fw(.5*U2full);del U2full
 Ppressure=Piso=0.
 for i in range(3):
  dpi=inv(1j*ks[i]*p)
  for a in range(0,m,8):
   s=slice(a,min(a+8,m));us=[x[s] for x in u];os=[x[s] for x in om];rr=dot(os,os);gdot=dot(us,os);U2=dot(us,us)
   L=[cr(us,os,j) for j in range(3)];L2=dot(L,L)
   p_eta=-2*rr*us[i]*dpi[s];p_chi=p_eta+2*gdot*os[i]*dpi[s]
   for x in result.values():
    Ba=L2>x['ell_a']*rr;Ca=U2>x['ell_a']
    x['eta_pressure_C']+=float(np.sum(p_eta,where=Ca))/m**3/N**2
    x['chi_pressure_B']+=float(np.sum(p_chi,where=Ba))/m**3/N**2
  del dpi
  for j in range(i,3):
   hij=inv(-ks[i]*ks[j]*p)
   ssum=isosum=0.
   for a in range(0,m,8):
    s=slice(a,min(a+8,m));ssum-=float(np.sum(om[i][s]*om[j][s]*hij[s]))/m**3
    if i==j:
     rr=dot([v[s] for v in om],[v[s] for v in om])
     isosum-=float(np.sum(rr*hij[s]))/(3*m**3)
   Ppressure+=ssum*(1 if i==j else 2);Piso+=isosum
   del hij
 return dict(tag=tag,t=t,n=n,cut=K,padded=m,checkpoint_sha256=sha,nu=nu,E=Echeck,Z=Zcheck,H=directH,L=Llog,gamma=gamma,ell=ell,original_mismatch=original_mismatch,original_B_r2_fraction=original_B_r2/Z,pressure_total=Ppressure,pressure_iso=Piso,pressure_deviatoric=Ppressure-Piso,pressure_reported=float(row['Pprime_pressure']),pressure_residual=Ppressure-float(row['Pprime_pressure']),result=result,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':print(json.dumps(read(sys.argv[1])),flush=True)
