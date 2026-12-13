"""Targeted fifth-order correction; periodic Galerkin experiment, not interval certificate."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
import test as base

def run(A,N,L,dt,nu=.08,T=2.4):
 base.A=A; base.nu=nu; base.a=nu-base.K*base.b-base.eta
 g=base.G(N,L);u0=g.initial().sum(0);zero=np.zeros_like(u0)
 w=np.stack([u0,u0,u0,u0,zero,zero]);ns=round(T/dt);assert abs(ns*dt-T)<1e-10
 nr=max(1,round(.04/dt));rows=[];loss=0.;E0=.5*g.ip(u0,u0)
 def H(t):return np.exp(-nu*t*g.s2)*u0
 def mixed(a,b):
  return g.P(g.F(g.cross(g.I(a),g.I(1j*g.cross(g.k,b)))+g.cross(g.I(b),g.I(1j*g.cross(g.k,a)))))
 def rhs(t,w):
  u,p1,p2,p3,z,y=w;h=H(t);d1=p1-h;d2=p2-p1
  return np.stack([g.Nl(u),g.Nl(h),g.Nl(p1),g.Nl(p2),mixed(h,d2),mixed(d1,d2)+mixed(h,z)])-nu*g.s2*w
 def diss(u):return nu*g.ip(u,g.s2*u)
 for i in range(ns+1):
  t=i*dt
  if i%nr==0 or i==ns:
   u,p1,p2,p3,z,y=w;h=H(t);d1=p1-h;d2=p2-p1;v=p2+z;V=v+y;N1=g.Nl(p1);N2=g.Nl(p2);R=N1+mixed(h,d2)+mixed(d1,d2)+mixed(h,z)-g.Nl(V)
   split=-g.Nl(d2)-mixed(p2-h,z)-g.Nl(z)-mixed(v,y)-g.Nl(y)
   row={'t':t,'energy':.5*g.ip(u,u),'balance':.5*g.ip(u,u)-E0+loss,'split_defect':g.chi(R-split,-1),'chi_u':g.chi(u,-1)}
   for name,ref,res in [('p2',p2,N1-N2),('corr4',v,N1+mixed(h,d2)-g.Nl(v)),('corr5',V,R),('p3',p3,N2-g.Nl(p3))]:
    M,old,G,disc=g.gamma(ref);row[name]={'X':g.chi(u-ref,-1),'F':g.chi(res,-1),'chi':g.chi(ref,-1),'Gamma':G,'Gamma_old':old}
   rows.append(row)
  if i==ns:break
  k1=rhs(t,w);w2=w+dt*k1/2;k2=rhs(t+dt/2,w2);w3=w+dt*k2/2;k3=rhs(t+dt/2,w3);w4=w+dt*k3;k4=rhs(t+dt,w4)
  loss+=dt*(diss(w[0])+2*diss(w2[0])+2*diss(w3[0])+diss(w4[0]))/6;w+=dt*(k1+2*k2+2*k3+k4)/6
  if not np.isfinite(w).all():raise RuntimeError('nonfinite')
 times=np.array([r['t'] for r in rows]);summary={}
 for name in ('p2','corr4','corr5','p3'):
  f=np.array([r[name]['F'] for r in rows]);rate=np.array([r[name]['Gamma'] for r in rows]);integ=cumulative_trapezoid(rate,times,initial=0);Y=np.exp(integ)*cumulative_trapezoid(np.exp(-integ)*f,times,initial=0)
  summary[name]={'X_T':rows[-1][name]['X'],'int_F':float(np.trapz(f,times)),'int_Gamma':float(integ[-1]),'Y_T':float(Y[-1]),'exit_sum':float(rows[-1][name]['chi']+Y[-1]),'max_X_minus_Y':float(max(r[name]['X']-y for r,y in zip(rows,Y))),'first_X_above_barrier':next((r['t'] for r in rows if r[name]['X']>=base.b),None)}
 u,p1,p2,p3,z,y=w;V=p2+z+y;gg=base.G(2*N,L)
 def extend(x):
  out=np.zeros((3,gg.N,gg.N,gg.N//2+1),complex);i,j,k=np.where(g.mask);ix=np.rint(g.k[0,i,j,k]*L/(2*np.pi)).astype(int);iy=np.rint(g.k[1,i,j,k]*L/(2*np.pi)).astype(int);out[:,ix%gg.N,iy%gg.N,k]=x[:,i,j,k];return gg.P(out)
 ret=(abs(gg.k*L/(2*np.pi))<N/3-1e-10).all(0);nv=gg.Nl(extend(V));nu_full=gg.Nl(extend(u));summary['padded_final']={'corr5_omitted_residual_chi':gg.chi(nv*(~ret),-1),'corr5_full_residual_chi':rows[-1]['corr5']['F']+gg.chi(nv*(~ret),-1),'u_omitted_nonlinear_l2_fraction':float(np.sqrt(gg.ip(nu_full*(~ret),nu_full*(~ret))/gg.ip(nu_full,nu_full)))}
 out={'A':A,'N':N,'L':L,'dt':dt,'nu':nu,'T':T,'summary':summary,'max_split_defect':max(r['split_defect'] for r in rows),'max_energy_balance':max(abs(r['balance']) for r in rows),'rows':rows};path=Path(__file__).parent/f'exit64_A{A:g}_N{N}_L{L:g}_dt{dt:g}_nu{nu:g}_T{T:g}.json';path.write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),*(float(x) for x in sys.argv[5:]))
