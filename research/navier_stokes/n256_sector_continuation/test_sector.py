"""Independent full material tangent regression on the existing small packet fixture only."""
import json
import numpy as np
from scipy import fft
from fourier import Grid,avg,dot
from lifecycle import packet,base
from stream_b import diagnostics
from sector import sectors,embed
from run256 import spect,eligible
from adaptive import split_rhs
g=Grid(20,.00265);h=packet(g,1);M=spect(g,h)['Z']
with fft.set_workers(1):
 for t in (0.,.04):
    d=diagnostics(g,h,M,None,t)
    r=sectors(g,h,d['E'],d['Z'],d['P'],d['D'],t)
    a=spect(g,h)
    assert max(abs(a[k]-d[k]) for k in ('E','Z','D'))<1e-10
    # independent full-field direct material derivatives (same padded samples)
    b=Grid(4*g.K+2,g.nu,g.K);qh=embed(h,g.n,g.K,b.n); wh=b.curl(qh);u=b.inv(qh);w=b.inv(wh)
    L=np.cross(u,w,axisa=0,axisb=0,axisc=0);c=b.inv(b.k2*qh)
    ut=b.project(b.f(L))-g.nu*b.k2*qh; wt=b.curl(ut)
    Du=b.inv(ut); Dw=b.inv(wt)
    for i,k in enumerate(b.k):
       Du+=u[i]*b.inv(1j*k*qh)
       Dw+=u[i]*b.inv(1j*k*wh)
    DtL=np.cross(Du,w,axisa=0,axisb=0,axisc=0)+np.cross(u,Dw,axisa=0,axisb=0,axisc=0)
    z=d['Z'];nr2=dot(w,w);q=np.divide(dot(L,L),z*nr2,out=np.zeros_like(nr2),where=nr2>0)
    dq=np.divide(2*dot(L,DtL)-2*q*z*dot(w,Dw),z*nr2,out=np.zeros_like(nr2),where=nr2>0)-q*d['H']/z
    shifted=c-d['Z']/d['E']*u;local=dot(L,shifted)-g.nu*dot(shifted,shifted)
    chi=(dot(L,L)-z*nr2)/(z*z)
    dchi=(2*dot(L,DtL)-d['H']*nr2-2*z*dot(w,Dw))/(z*z)-2*d['H']*chi/z
    dif={};chidif={}
    for eps in (.08,.04,.02):
       key=str(int(100*eps)).zfill(2);delta=np.maximum(0.,1-abs(q-1)/eps)/eps
       diff=abs(avg(local*delta*dq)-r['flux_total_eps'+key]);dif[key]=diff;assert diff<1e-8,diff
       a=np.clip(chi/eps,0.,1.);delta_chi=6*a*(1-a)/eps
       diff=abs(avg(local*delta_chi*dchi)-r['chi_flux_total_eps'+key]);chidif[key]=diff;assert diff<1e-8,diff
    print(json.dumps({'t':t,'hb':r['H_B'],'hc':r['H_B_minus_d0'],'volume':r['B_volume_fraction'],'defect':r['signed_balance_defect'],'flux_differences':dif,'chi_flux_differences':chidif,'flux_total':r['flux_total_eps04']}))
    for j in range(10):
      dt=.004;k1=split_rhs(g,h);k2=split_rhs(g,h+dt*k1/2);k3=split_rhs(g,h+dt*k2/2);k4=split_rhs(g,h+dt*k3)
      h+=dt/6*(k1+2*k2+2*k3+k4)
