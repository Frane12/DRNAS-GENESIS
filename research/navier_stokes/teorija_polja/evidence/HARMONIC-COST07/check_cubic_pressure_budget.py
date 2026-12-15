"""Frozen-field T3 cubic pressure audit; no new evolution."""
import sys,json,zipfile,tempfile,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import sympy as sp

def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def symbolic():
 x,y,z=sp.symbols('x y z',real=True);u=sp.Matrix([sp.sin(y),0,sp.sin(x)-sp.cos(x)*sp.sin(y)]);A=sp.Matrix([0,-sp.cos(x)-sp.sin(x)*sp.sin(y),-sp.cos(y)])
 def curl(v):return sp.Matrix([sp.diff(v[2],y)-sp.diff(v[1],z),sp.diff(v[0],z)-sp.diff(v[2],x),sp.diff(v[1],x)-sp.diff(v[0],y)])
 J=u.jacobian((x,y,z));w=curl(u);lap=u.applyfunc(lambda f:sum(sp.diff(f,g,2) for g in (x,y,z)))
 def avg(f):
  for g in (x,y,z):f=sp.integrate(sp.expand(f),(g,0,2*sp.pi))/(2*sp.pi)
  return sp.simplify(f)
 vals=[avg(u.dot(u)/2),avg(w.dot(w)),avg(lap.dot(lap)),avg(w.dot((J+J.T)*w/2)),avg((-lap).dot(u.cross(w)))]
 assert vals==[sp.Rational(5,8),sp.Rational(3,2),2,sp.Rational(1,4),sp.Rational(1,4)]
 assert sp.trace(J)==0 and all(sp.simplify(v)==0 for v in curl(A)-u)
 e,y0,x0,p,nu,a,l=sp.symbols('e y0 x0 p nu a l',positive=True);c=p/y0;D=nu*(x0/y0-y0/(2*e));A0=nu*y0/e;B=D+A0;ld=(D-c*a*l)/l;ad=a*(-A0-3*(D-c*a*l))/(2*l*l);E=e*a*a*l**3;Y=y0*a*a*l;X=x0*a*a/l;P=p*a**3;q=a*l
 deriv=lambda f:sp.diff(f,a)*ad+sp.diff(f,l)*ld
 res=[deriv(E)+nu*Y,deriv(Y)-2*(P-nu*X),l*l*deriv(q)-q*(c*q-B)/2,l*l*deriv(1/q)-(B/q-c)/2];assert all(sp.simplify(v)==0 for v in res)
 return dict(periodic_normalized=[str(v) for v in vals],countermodel_residuals=[str(sp.simplify(v)) for v in res])
def evaluate(fr,n,m,nu,cuts):
 f=np.rint(fft.fftfreq(n)*n);k=np.array(np.meshgrid(f,f,np.arange(n//2+1),indexing='ij'));k2=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=m)&(k2>0);kd=k.copy();kd[abs(kd)==n//2]=0;kd2=np.sum(kd*kd,axis=0);inds=np.ix_(np.arange(-m,m+1),np.arange(-m,m+1),np.arange(m+1))
 inv=lambda v:fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);ft=lambda v:fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1);dot=lambda v,w:np.sum(v*w,axis=0);cross=lambda v,w:np.cross(v,w,axisa=0,axisb=0,axisc=0)
 uh=np.zeros_like(k,dtype=complex);uh[(slice(None),)+inds]=fr;u=inv(uh);s=np.sqrt(dot(u,u));e=np.divide(u,s[None],out=np.zeros_like(u),where=s[None]>0);om=inv(1j*cross(k,uh));L=cross(u,om);lh=ft(L);gh=-1j*dot(kd,lh)/np.maximum(kd2,1.);g=inv(gh);gradg=inv(1j*kd*gh);projected=(lh-k*(dot(k,lh)/np.maximum(k2,1.)))*mask;dut=inv(projected-nu*k2*uh);lap=inv(-k2*uh);rem=dut-nu*lap-L+gradg
 ds=[];grad2=np.zeros_like(s)
 for j in range(3):
  du=inv(1j*k[j]*uh);ds.append(dot(e,du));grad2+=dot(du,du)
 ds=np.array(ds);ds2=dot(ds,ds);adv_s=dot(u,ds);rows=[]
 for cutoff in cuts:
  v=np.maximum(s-cutoff,0.);test=e*v[None]**2;W=-np.mean(dot(test,gradg));Wibp=np.mean(g*np.divide(v*(s+cutoff),s*s,out=np.zeros_like(s),where=s>cutoff)*adv_s);D=np.mean(v*ds2);ang=np.mean(np.divide(v*v,s,out=np.zeros_like(s),where=s>cutoff)*(grad2-ds2));visc=nu*np.mean(dot(test,lap));P=np.mean(dot(test,rem));direct=np.mean(dot(test,dut));C=np.mean(v**3)/3;A=np.mean(v*g*g)
  rows.append(dict(k=float(cutoff),tail_cells=int(np.count_nonzero(v)),C=float(C),D=float(D),ang=float(ang),W=float(W),W_ibp=float(Wibp),A=float(A),projection=float(P),chain=float(direct),visc=float(visc),visc_ibp_defect=float(visc+nu*(2*D+ang)),rotation_defect=float(direct-W-P-visc),pressure_ibp_defect=float(W-Wibp),young_cauchy_defect=float(max(0,Wibp*Wibp-4*A*D))))
 return float(s.max()),rows
def run(root,case):
 meta=json.loads((root/case/'meta.json').read_text());st=root/case/'states.npy';assert sha(st)==meta['hash'];states=np.load(st,mmap_mode='r');N,M,nu=meta['N'],meta['M'],meta['nu'];time,E,Y=np.asarray(meta['trace'])[:,:3].T;H=np.maximum.accumulate(Y);k0,_=evaluate(states[0],2*N,M,nu,[]);sel=np.rint(np.linspace(0,len(states)-1,17)).astype(int);data=[];high=[]
 for i in sel:
  cuts=[k0*np.sqrt(H[i]/Y[0]),.5*k0*np.sqrt(H[i]/Y[0])];_,rows=evaluate(states[i],N,M,nu,cuts);data.append(dict(i=int(i),t=float(time[i]),rows=rows));_,rr=evaluate(states[i],2*N,M,nu,cuts);high.append(dict(i=int(i),t=float(time[i]),rows=rr))
 def summary(data):
  out=[]
  for j in range(2):
   rows=[d['rows'][j] for d in data];active=[r for r in rows if r['tail_cells']>0];tol=1e-10
   out.append(dict(active=len(active),inactive=len(rows)-len(active),W_pos=sum(r['W']>tol for r in active),W_neg=sum(r['W']<-tol for r in active),W_max=max(r['W'] for r in rows),W_min=min(r['W'] for r in rows),max_rotation_defect=max(abs(r['rotation_defect']) for r in rows),max_visc_ibp_defect=max(abs(r['visc_ibp_defect']) for r in rows),max_pressure_ibp_defect=max(abs(r['pressure_ibp_defect']) for r in rows),max_young_cauchy_defect=max(r['young_cauchy_defect'] for r in rows),max_projection=max(abs(r['projection']) for r in rows),max_action=max(r['A'] for r in rows)))
  return out
 diff=[{key:max(abs(d['rows'][j][key]-a['rows'][j][key]) for d,a in zip(high,data)) for key in ('W','D','ang','A','projection','C')} for j in range(2)]
 return dict(case=case,N=N,nu=nu,dt=meta['dt'],sample_stride=meta['stride'],state_sha=meta['hash'],k0_sampled_2N=k0,native=summary(data),oversampled=summary(high),max_abs_grid_difference=diff,rows_native=data,rows_oversampled=high)
if __name__=='__main__':
 archive,out=map(Path,sys.argv[1:]);assert sha(archive)=='a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1';result=dict(archive_run=49536885308,source_head='399b021b06bbb6d8d3e3605bac5519e508233961',sha=sha(archive),symbolic=symbolic(),scope='T3 spatial means; fixed spectral fields; native and 2N quadrature, no new evolution, no continuous-time certification; k0 sampled not rigorous sup; second cutoff diagnostic, H_k(0) need not vanish',cases=[])
 with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(archive) as z:
  root=Path(td);z.extractall(root)
  for case in ('hold36','hold48','hold_dt'):
   row=run(root,case);result['cases'].append(row);print(case,row['native'],row['oversampled'],flush=True)
 out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
