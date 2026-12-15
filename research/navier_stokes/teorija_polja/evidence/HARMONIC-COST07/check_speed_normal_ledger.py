"""Frozen-field normal pressure ledger: no evolution, T3 means only.
Usage: python DRNAS_speed_normal_ledger.py fields.zip summary.json
"""
import sys,json,zipfile,tempfile,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import sympy as sp

def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def symbolic():
 p=sp.Matrix([1,0,0]);q=sp.Matrix([0,2,0]);a=sp.Matrix([0,1,0]);b=sp.Matrix([1,0,0]);k=p+q
 P=sp.eye(3)-k*k.T/k.dot(k);v=P*((a.dot(q))*b+(b.dot(p))*a)
 assert p.dot(a)==q.dot(b)==0 and k.dot(v)==0 and v.dot(v)==sp.Rational(9,5)
 t,z,A=sp.symbols('t z A',positive=True)
 ratio=sp.simplify((A*t*t)/sp.integrate(A*z*z,(z,0,t)));assert ratio==3/t
 return dict(projected_cross=[str(x) for x in v],norm_sq=str(v.dot(v)),birth_ratio=str(ratio))

def fields(fr,n,m,nu):
 f=np.rint(fft.fftfreq(n)*n);k=np.array(np.meshgrid(f,f,np.arange(n//2+1),indexing='ij'));k2=np.sum(k*k,axis=0);kd=k.copy();kd[abs(kd)==n//2]=0;kd2=np.sum(kd*kd,axis=0);inds=np.ix_(np.arange(-m,m+1),np.arange(-m,m+1),np.arange(m+1))
 inv=lambda v:fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);ft=lambda v:fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);dot=lambda v,w:np.sum(v*w,axis=0);cross=lambda v,w:np.cross(v,w,axisa=0,axisb=0,axisc=0)
 uh=np.zeros_like(k,dtype=complex);uh[(slice(None),)+inds]=fr;u=inv(uh);s=np.sqrt(dot(u,u));e=np.divide(u,s[None],out=np.zeros_like(u),where=s[None]>0);om=inv(1j*cross(k,uh));L=cross(u,om);lh=ft(L);pi=inv(-1j*dot(kd,lh)/np.maximum(kd2,1.));g=np.array([dot(e,inv(1j*k[j]*uh)) for j in range(3)]);G2=dot(g,g);q=dot(e,g);c2=np.divide(q*q,G2,out=np.zeros_like(s),where=G2>0);return s,pi,G2,q,c2

def eval_cut(f,cut):
 s,pi,G2,q,c2=f;v=np.maximum(s-cut,0.);w=v*c2;w_sum=np.sum(w);D=np.mean(v*G2);A=np.mean(v*pi*pi);V0=np.mean(w*pi*pi);coeff=np.divide(v*(s+cut),s,out=np.zeros_like(s),where=s>cut)*q
 W=np.mean(coeff*pi);c=np.zeros_like(s)
 if w_sum>0:
  # weighted affine fit c(s)=mean_pi + beta*(s-mean_s); only a diagnostic upper bound to level-wise minimum
  mu=np.sum(w*s)/w_sum;mp=np.sum(w*pi)/w_sum;var=np.sum(w*(s-mu)**2);beta=np.sum(w*(s-mu)*(pi-mp))/var if var>0 else 0.;c=mp+beta*(s-mu)
 V=np.mean(w*(pi-c)**2);Wc=np.mean(coeff*(pi-c));Vdot=np.mean(v*c2)
 return dict(cut=float(cut),active=int(np.count_nonzero(v)),D=float(D),A=float(A),V0=float(V0),V=float(V),W=float(W),Wc=float(Wc),normal_occupation=float(Vdot),scalar_cancel_defect=float(W-Wc),cauchy_defect=float(max(0,Wc*Wc-4*D*V)),variance_defect=float(max(0,V-V0,V0-A)))

def summarize(rows):
 def integ(k):return float(np.trapezoid([r[k] for r in rows],[r['t'] for r in rows]))
 return dict(nodes=len(rows),active=sum(r['active']>0 for r in rows),positive=sum(r['W']>1e-10 for r in rows),negative=sum(r['W']<-1e-10 for r in rows),integral_A=integ('A'),integral_V0=integ('V0'),integral_V=integ('V'),integral_W=integ('W'),integral_Wc=integ('Wc'),integral_D=integ('D'),max_cancel_defect=max(abs(r['scalar_cancel_defect']) for r in rows),max_cauchy_defect=max(r['cauchy_defect'] for r in rows),max_variance_defect=max(r['variance_defect'] for r in rows))

def main(archive,out):
 assert sha(archive)=='a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1'
 result=dict(scope='Frozen T3 states from HARMONIC-COST07; full Bernoulli pressure, not Pi_*; affine speed centering not exact conditional variance; trap on 17 sampled nodes, no continuous certification',archive_sha=sha(archive),run=49536885308,symbolic=symbolic(),cases=[])
 with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(archive) as z:
  assert z.testzip() is None;z.extractall(td);root=Path(td)
  for case in ('hold36','hold48','hold_dt'):
   m=json.loads((root/case/'meta.json').read_text());p=root/case/'states.npy';assert sha(p)==m['hash'];states=np.load(p,mmap_mode='r');N,M,nu=m['N'],m['M'],m['nu'];time,E,Y=np.asarray(m['trace'])[:,:3].T;H=np.maximum.accumulate(Y);k0=fields(states[0],2*N,M,nu)[0].max();indices=np.rint(np.linspace(0,len(states)-1,17)).astype(int);rows=[]
   for i in indices:
    for n in (N,2*N):
     f=fields(states[i],n,M,nu)
     for mult in (1.,.5):rows.append(dict(t=float(time[i]),index=int(i),grid=n,mult=mult,**eval_cut(f,mult*k0*np.sqrt(H[i]/Y[0]))))
   summary=[dict(grid=n,mult=mult,**summarize([r for r in rows if r['grid']==n and r['mult']==mult])) for n in (N,2*N) for mult in (1.,.5)]
   caseout=dict(case=case,N=N,dt=m['dt'],nu=nu,state_sha=m['hash'],sampled_k0=float(k0),summary=summary,rows=rows);result['cases'].append(caseout);print(case,summary,flush=True)
   out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
