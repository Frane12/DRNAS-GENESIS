"""Exact rational jet fixtures and numerical full-field acceleration decomposition audit."""
import json,numpy as np
from pathlib import Path
from fractions import Fraction as Q
import ourphysics as f
from fluid3d.core import hat
n=24;k,q,mask=f.physics.grid(n);field=f.Field(n);rows=[]
for A,nu in [(1,Q(2,25)),(1,Q(1,10)),(1,Q(3,25)),(-1,Q(1,10))]:
 a=f.physics.initial(dict(n=n,case='jet',d='1',amplitude=1),k,q,mask)*A
 j=field.observe(a,k,float(nu),None);r=f.row(a,k,q,mask,float(nu),field,np.array(j['peak']['x']),0.,.01)
 z=Q(A)**2;zp=Q(A)**3/4-Q(5,2)*nu*Q(A)**2;zpp=Q(15,16)*Q(A)**4-Q(5,2)*nu*Q(A)**3+7*nu**2*Q(A)**2
 actualzp=r['P']-r['D'];actualzpp=2*r['Z']**3*(r['Htau']+4*r['H']**2)
 assert abs(r['Z']-float(z))<1e-12 and abs(actualzp-float(zp))<1e-12 and abs(actualzpp-float(zpp))<1e-11
 rows.append(dict(A=A,nu=str(nu),Z=str(z),Zprime=str(zp),Zdoubleprime=str(zpp),actual_Z=r['Z'],actual_Zprime=actualzp,actual_Zdoubleprime=actualzpp,maximum_error=max(abs(r['Z']-float(z)),abs(actualzp-float(zp)),abs(actualzpp-float(zpp)))))
Path('exact_jet_controls.json').write_text(json.dumps(rows,indent=2)+'\n')
rows=[]
# All initial modes have |k_i|<=3, products <=6, retained K=7: this instantaneous
# comparison is not losing quadratic output modes. Do not equate this with a later continuum DNS.
for case in ['random','mixed','tg','jet']:
 a=f.physics.initial(dict(n=n,case=case,nu='1/10'),k,q,mask);ah=field.pad(a);kp=field.k;qp=field.q
 A=f.real(1j*ah[:,None]*kp);S=f.sym(A);w=f.curl(A);Sw=np.einsum('ij...,j...->i...',S,w)
 src=np.einsum('ij...,ji...->...',A,A);ph=hat(src)/np.maximum(qp,1);ph[0,0,0]=0;H=f.real(-kp[:,None]*kp*ph)
 C0=float(np.mean(np.sum(Sw*Sw,axis=0)-np.einsum('i...,ij...,j...->...',w,H,w)))
 gradw=[];B=0.;G=0.
 for ki in kp:
  dA=f.real(-ah[:,None]*kp*ki);wi=f.curl(dA);Bi=f.sym(dA);gradw.append(wi)
  G+=float(np.mean(np.einsum('i...,ij...,j...->...',wi,S,wi)));B+=float(np.mean(np.einsum('i...,ij...,j...->...',wi,Bi,w)))
 wg=np.stack(gradw,axis=1);T=float(np.mean(np.einsum('ij...,ki...,kj...->...',S,wg,wg)))
 C1=-4*G-6*B+2*T;C2=2*float(np.mean(np.sum(f.real(-qp*hat(w))**2,axis=0)))
 for nu in [.02,.1]:
  j=field.observe(a,k,nu,None);r=f.row(a,k,q,mask,nu,field,np.array(j['peak']['x']),0,.01)
  direct=2*r['Z']**3*(r['Htau']+4*r['H']**2);pred=C0+nu*C1+nu**2*C2
  rows.append(dict(case=case,nu=nu,C0=C0,C1=C1,C2=C2,transport_gradient_T=T,direct=direct,pred=pred,error=pred-direct))
  assert abs(pred-direct)<1e-10
Path('acceleration_decomposition_audit.json').write_text(json.dumps(rows,indent=2)+'\n')
print(max(abs(r['error']) for r in rows),'maximum acceleration decomposition error')
