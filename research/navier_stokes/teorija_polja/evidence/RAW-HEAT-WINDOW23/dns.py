"""Independent floating Fourier-Galerkin RK4 controls, not interval certificates."""
import numpy as np
from scipy.fft import fftn,ifftn
from pathlib import Path
from fractions import Fraction as F
import json,sys
from check import trial
A=.01;h=.0001;k=4;K=4;nu=.02;T=1/(nu*K*K);rho=1/16;lam=31/32*nu*K*K
certificate=trial(F(1,100),F(1,10000),K,k,F(1,50))
assert certificate['new_pass'] and not certificate['old_pass']
def run(n,steps):
    z=np.arange(n)*2*np.pi/n; x,y,zz=np.meshgrid(z,z,z,indexing='ij');f=np.fft.fftfreq(n,1/n).astype(int);q=np.array(np.meshgrid(f,f,f,indexing='ij'));q2=np.sum(q*q,axis=0);mask=np.all(3*np.abs(q)<n,axis=0);inv=np.divide(1.,q2,out=np.zeros_like(q2,dtype=float),where=q2!=0)
    W=np.clip((q2/K**2-1)/3,0,1);U=np.clip((4*q2/K**2-1)/3,0,1);V=W-rho*U
    def fft(a):return fftn(a,axes=(1,2,3))/n**3
    def ifft(a):return (ifftn(a,axes=(1,2,3))*n**3).real
    def proj(a):return a-q*(np.sum(q*a,axis=0)*inv)
    def curl(a):return 1j*np.cross(q,a,axisa=0,axisb=0,axisc=0)
    def rot(a):return proj(fft(np.cross(ifft(a),ifft(curl(a)),axisa=0,axisb=0,axisc=0)))*mask
    def adv(a):
        u=ifft(a);b=-sum(u[i]*ifft(1j*q[i]*a) for i in range(3));return proj(fft(b))*mask
    def rhs(a):return rot(a)-nu*q2*a
    v0=proj(fft(np.array([A*np.sin(y),h*np.sin(k*zz),h*np.sin((k+1)*x)])))*mask
    v=v0.copy(); dt=T/steps;rows=[];maxdiv=0;maxop=0
    for j in range(steps+1):
        t=j*dt;ref=v0*np.exp(-nu*q2*t);err=v-ref;power=np.sum(abs(v)**2,axis=0);B=float(np.sum(U*power)/2);Z=float(np.sum(V*power)/2);e0=float(np.sqrt(np.sum(abs(err)**2)));e1=float(np.sqrt(np.sum(q2*abs(err)**2)))
        rows.append([t,B,Z,e0,e1,float(np.sum(power)/2)]);maxdiv=max(maxdiv,float(np.max(abs(np.sum(q*v,axis=0)))))
        if j in (0,steps//2,steps):maxop=max(maxop,float(np.linalg.norm((rot(v)-adv(v)).ravel())))
        if j==steps:break
        a=rhs(v);b=rhs(v+dt*a/2);c=rhs(v+dt*b/2);d=rhs(v+dt*c);v=(v+dt*(a+2*b+2*c+d)/6)*mask
    r=np.array(rows);zplus=np.maximum(r[:,2],0);rolling=np.minimum.accumulate(np.exp(lam*r[:,0])*zplus);action=np.max(zplus-np.exp(-lam*r[:,0])*rolling)/np.max(r[:,1]);E0=float(F(certificate['E0']));E1=float(F(certificate['E1']));bound=float(F(certificate['new']));assert np.max(r[:,3])<=E0+1e-14 and np.max(r[:,4])<=E1+1e-14 and action<=bound+1e-12
    np.savez_compressed(Path(__file__).with_name(f'field_{n}_{steps}.npz'),v=v,rows=r)
    out=dict(n=n,steps=steps,dt=dt,T=T,max_l2=float(max(r[:,3])),max_grad=float(max(r[:,4])),sampled_action=float(action),max_div=maxdiv,max_advection_rotation=maxop,energy0=float(r[0,5]),energyT=float(r[-1,5]),final_Z_over_B=float(r[-1,2]/r[-1,1]),max_edge=float(np.sum(q2**2*np.sum(abs(v)**2,axis=0)*(np.max(abs(q),axis=0)>=int(n/3)-1))/np.sum(q2**2*np.sum(abs(v)**2,axis=0))))
    print(out,flush=True);return out
if __name__=='__main__':
    out=[run(n,s) for n,s in [(32,128),(32,256),(40,128)]]
    def load(n,s):return np.load(Path(__file__).with_name(f'field_{n}_{s}.npz'))['v']
    a,b,c=load(32,128),load(32,256),load(40,128)
    inds=np.fft.fftfreq(32,1/32).astype(int)%40
    common=c[:,inds][:,:,inds][:,:,:,inds];cc=c.copy();cc[:,inds[:,None,None],inds[None,:,None],inds[None,None,:]]=0
    dt_diff=float(np.linalg.norm((a-b).ravel()));space_diff=float(np.sqrt(np.linalg.norm((a-common).ravel())**2+np.linalg.norm(cc.ravel())**2))
    result=dict(runs=out,absolute_dt_difference=dt_diff,absolute_space_difference=space_diff,scope='floating periodic Galerkin controls only; no R3 claim')
    Path(__file__).with_name('dns.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
