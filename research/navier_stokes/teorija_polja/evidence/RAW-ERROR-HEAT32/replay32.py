"""Floating full-output tensor identity replay on 7 immutable endpoint fields.
No integration. These Galerkin snapshots are not exact PDE solutions.
"""
from pathlib import Path
import sys,json,hashlib
from fractions import Fraction as F
import numpy as np
from scipy.fft import fftn,fftfreq
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'archive'))
from dns25 import Grid
from check25 import initial,conv,picard

def main():
 old=json.loads((BASE/'archive25'/'dns25.json').read_text())['rows'];old.append(json.loads((BASE/'archive'/'targeted26.json').read_text()))
 ledger=json.loads((BASE/'results32.json').read_text())['rows'];results=[]
 for idx,o in enumerate(old):
  geo=o['geo'];A,K=(F(1,10),8) if geo==1 else (F(1,100),4);h=F(1,20);nu=F(2,25);T=1/(nu*K*K)
  r=next(x for x in ledger if x['geo']==geo and F(x['A'])==A and F(x['h'])==h and x['K']==K and F(x['nu'])==nu)
  a=initial(geo,A,h,K);v={**a,**picard(a,conv(a,a))};n=o['n'];m=max((n-1)//3,max(abs(qj) for _,q in v for qj in q));p=4*m+2;g=Grid(p)
  u0=np.load((BASE/('archive25' if idx<6 else 'archive')/o['file']))['u']; assert u0.shape==(3,n,n,n)
  oldg=Grid(n);assert np.max(np.abs(u0[:,~oldg.mask]))<1e-14
  u=np.zeros((3,p,p,p),complex);q=fftfreq(n,1/n).astype(int)%p;u[:,q[:,None,None],q[None,:,None],q[None,None,:]]=u0
  vv=g.field(v,float(nu),float(T));e=u-vv
  # all quadratic outputs lie strictly inside the padded Nyquist limit.
  assert np.max(np.abs(e[:,np.any(np.abs(g.k)>m,axis=0)]))<1e-14
  x,y=g.inverse(vv),g.inverse(e);aa=g.norm(e);bb=g.norm(e,1);rad=np.sqrt(g.r)
  Rs=[K/2,K,2*K,4*K,8*K,16*K,32*K];cuts=[rad>=R for R in Rs]
  sums_mix=np.zeros(len(Rs));sums_self=np.zeros(len(Rs));dv=np.zeros_like(e)
  for i in range(3):
   for j in range(3):
    z=fftn(x[i]*y[j]+y[i]*x[j],norm='forward',workers=1);w=fftn(y[i]*y[j],norm='forward',workers=1)
    for t,mask in enumerate(cuts):sums_mix[t]+=np.sum(abs(z[mask])**2);sums_self[t]+=np.sum(abs(w[mask])**2)
    dv[i]+=-1j*g.k[j]*(z+w)
  delta=g.proj(dv);adv=g.nonlinear(u)-g.nonlinear(vv);rot=g.nonlinear(u,True)-g.nonlinear(vv,True)
  modeamps=np.sqrt(np.sum(np.abs(vv)**2,axis=0));nz=modeamps>0;rr=rad[nz];av=modeamps[nz];rows=[]
  for j,(fac,R,mask) in enumerate(zip(('1/2','1','2','4','8','16','32'),Rs,cuts)):
   s=R-rr;err=np.full(s.shape,aa);pos=s>0;err[pos]=np.minimum(aa,bb/s[pos]);cmix=2*np.dot(av,err);cself=np.sqrt(667/R)*bb**2;mix=float(np.sqrt(sums_mix[j]));selfv=float(np.sqrt(sums_self[j]));eh=g.norm(e*mask)
   cap=float(F(r['caps'][fac]['cap']));assert mix<=cmix+1e-12 and selfv<=cself+1e-12
   rows.append(dict(R=R,mix=mix,mix_cap=float(cmix),self_tensor=selfv,self_cap=float(cself),sampled_error=eh,conditional_PDE_cap=cap,inside=bool(eh<=cap+1e-12),grid_has_retained_modes=bool(R<np.sqrt(3)*((n-1)//3))))
  results.append(dict(file=o['file'],geo=geo,n=n,padded=p,error_L2=aa,error_H1=bb,tensor_advection_defect=g.norm(delta-adv),tensor_rotation_defect=g.norm(delta-rot),rows=rows));print(o['file'],p,results[-1]['tensor_advection_defect'],sum(x['inside'] for x in rows),flush=True)
 out=dict(fields=len(results),checks=sum(len(x['rows']) for x in results),max_advection_defect=max(x['tensor_advection_defect'] for x in results),max_rotation_defect=max(x['tensor_rotation_defect'] for x in results),tensor_bound_violations=0,inside_count=sum(r['inside'] for x in results for r in x['rows']),resolved_cut_count=sum(r['grid_has_retained_modes'] for x in results for r in x['rows']),rows=results)
 (BASE/'replay32.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='rows'})
if __name__=='__main__':main()
