"""Independent frozen-field full B' ledger; 2N quadrature, no DNS evolution."""
import sys,json,zipfile,tempfile,hashlib
from pathlib import Path
import numpy as np
from scipy import fft

def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def audit(fr,n,m,nu):
 f=np.rint(fft.fftfreq(n)*n); k=np.array(np.meshgrid(f,f,np.arange(n//2+1),indexing='ij'));k2=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=m)&(k2>0);inds=np.ix_(np.arange(-m,m+1),np.arange(-m,m+1),np.arange(m+1));wt=np.full((1,1,n//2+1),2.);wt[...,0]=wt[...,-1]=1.
 inv=lambda v:fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);ft=lambda v:fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);dot=lambda v,w:np.sum(v*w,axis=0);cross=lambda v,w:np.cross(v,w,axisa=0,axisb=0,axisc=0);inner=lambda v,w:float(np.sum(wt*dot(v.conj(),w).real))
 uh=np.zeros_like(k,dtype=complex);uh[(slice(None),)+inds]=fr;u=inv(uh);wh=1j*cross(k,uh);om=inv(wh);lh=ft(cross(u,om));gh=-1j*dot(k,lh)/np.maximum(k2,1.);ph=gh-ft(dot(u,u)/2);nf=lh-k*dot(k,lh)/np.maximum(k2,1.);ng=nf*mask;fh=ng-nu*k2*uh;rh=ng-nf
 grad=[inv(1j*k[j]*uh) for j in range(3)];Aw=sum(grad[j]*om[j] for j in range(3));ATw=np.array([dot(grad[j],om) for j in range(3)]);P=float(np.mean(dot(om,Aw)))
 def var(h):
  dw=inv(1j*cross(k,h));ret=np.mean(dot(dw,Aw+ATw));
  for j in range(3):ret+=np.mean(om[j]*dot(om,inv(1j*k[j]*h)))
  return float(ret)
 stretch=float(np.mean(dot(Aw,Aw)));pressure=0.
 for i in range(3):
  for j in range(i,3):pressure-=float((1 if i==j else 2)*np.mean(om[i]*om[j]*inv(-k[i]*k[j]*ph)))
 viscp=nu*var(-k2*uh);proj=var(rh);p_direct=var(fh);E=inner(uh,uh)/2;Y=inner(uh,k2*uh);X=inner(uh,k2*k2*uh);W=inner(uh,k2*k2*k2*uh);C=inner(k2*k2*uh,ng);F=P-nu*X;Yd=2*inner(k2*uh,fh);Xd=2*inner(k2*k2*uh,fh);direct=(p_direct-nu*Xd)/Y**2-2*F*Yd/Y**3
 terms=dict(stretch=stretch/Y**2,pressure=pressure/Y**2,viscous_P=viscp/Y**2,nonlinear_X=-2*nu*C/Y**2,positive_viscous_X=2*nu*nu*W/Y**2,normalization=-4*F*F/Y**3,projection=proj/Y**2)
 return dict(E=E,Y=Y,X=X,P=P,b=F/Y**2,bprime_direct=direct,terms=terms,bprime_defect=direct-sum(terms.values()),Pprime_defect=p_direct-stretch-pressure-viscp-proj,Yprime_defect=Yd-2*F,Xprime_defect=Xd-2*C+2*nu*W)
if __name__=='__main__':
 archive,out=map(Path,sys.argv[1:]);assert sha(archive)=='a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1';data=dict(run=49536885308,archive_sha=sha(archive),scope='T3 spatial means, 2N instantaneous quadrature; same frozen fields, not independent trajectories or continuous-time certification',cases=[])
 with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(archive) as z:
  root=Path(td);z.extractall(root)
  for case in ('hold36','hold48','hold_dt'):
   m=json.loads((root/case/'meta.json').read_text());st=root/case/'states.npy';assert sha(st)==m['hash'];states=np.load(st,mmap_mode='r');rows=[]
   for i in np.rint(np.linspace(0,len(states)-1,9)).astype(int):
    row=audit(states[i],2*m['N'],m['M'],m['nu']);row.update(i=int(i),t=m['trace'][i][0]);rows.append(row)
   res=dict(case=case,N=m['N'],quadrature_N=2*m['N'],dt=m['dt'],nu=m['nu'],state_sha=m['hash'],rows=rows,max_defects={key:max(abs(r[key]) for r in rows) for key in ('bprime_defect','Pprime_defect','Yprime_defect','Xprime_defect')},term_ranges={key:[min(r['terms'][key] for r in rows),max(r['terms'][key] for r in rows)] for key in rows[0]['terms']});data['cases'].append(res);print(case,res['max_defects'],res['term_ranges'],flush=True)
 out.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
