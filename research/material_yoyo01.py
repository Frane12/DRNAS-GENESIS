import argparse,json
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.integrate import cumulative_trapezoid

def run(N,A,nu,R0,r,T,fac):
    L=2*np.pi; x=np.arange(N)*L/N-np.pi
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij'); R=np.hypot(X,Y)
    k=np.fft.fftfreq(N,1/N); kz=np.fft.rfftfreq(N,1/N)
    K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],kz[None,None,:]))
    K2=np.sum(K*K,axis=0); safe=np.where(K2==0,1,K2)
    mask=np.all(abs(K)<N/3,axis=0)
    def fft(u): return rfftn(u,axes=(-3,-2,-1))
    def inv(h): return irfftn(h,s=(N,N,N),axes=(-3,-2,-1))
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(h):
        v=(h-K*np.sum(K*h,axis=0)/safe)*mask
        v[:,0,0,0]=0
        return v
    s=np.exp(-((R-R0)**2+Z*Z)/r**2)*(1+.2*np.cos(3*np.arctan2(Y,X)))
    h=proj(1j*cross(K,fft(np.array([-Y*s,X*s,0*s])))/safe)
    h*=A/np.sqrt(np.mean(np.sum(inv(h)**2,axis=0)))
    m=fft(np.exp(-((R-R0)**2+Z*Z)/.8**2))*mask
    def rhs(h,m):
        u=inv(h); w=inv(1j*cross(K,h))
        # Dealiased scalar transport in conservative form; no scalar diffusion.
        dm=-1j*np.sum(K*fft(u*inv(m)),axis=0)*mask
        return proj(fft(cross(u,w)))-nu*K2*h,dm
    def stat(t,h,m):
        u=inv(h); w=inv(1j*cross(K,h)); chi=inv(m); gm=inv(1j*K*m)
        e=.5*np.sum(u*u,axis=0); rot=fft(cross(u,w))
        ph=-1j*np.sum(K*rot,axis=0)/safe; ph[0,0,0]=0
        p=inv(ph)-e+e.mean()
        du=[inv(1j*K[i]*h) for i in range(3)]
        ge=np.array([np.sum(u*d,axis=0) for d in du])
        JP=np.mean(p*np.sum(u*gm,axis=0))
        JV=-nu*np.mean(np.sum(ge*gm,axis=0))
        DB=nu*np.mean(chi*sum(np.sum(d*d,axis=0) for d in du))
        dh,dm=rhs(h,m)
        direct=np.mean(chi*np.sum(u*inv(dh),axis=0)+e*inv(dm))
        return [t,e.mean(),.5*np.mean(np.sum(w*w,axis=0)),np.mean(chi*e),JP,JV,DB,direct-JP-JV+DB,direct,chi.mean(),np.mean(chi**2),chi.min(),chi.max(),np.mean(np.maximum(-chi,0)),np.mean(np.maximum(chi-1,0)),float(np.max(abs(np.sum(K*h,axis=0))))/N**3]
    rows=[stat(0,h,m)]; t=0.; target=min(.025,T)
    while t<T-1e-10:
        vmax=np.max(np.sqrt(np.sum(inv(h)**2,axis=0)))
        dt=min(fac*.35*(L/N)/max(vmax,1e-10),fac*1.0/(nu*3*(N//3-1)**2),target-t,T-t)
        a,b=rhs(h,m); c,d=rhs(h+dt*a/2,m+dt*b/2)
        f,g=rhs(h+dt*c/2,m+dt*d/2); j,k=rhs(h+dt*f,m+dt*g)
        h+=dt*(a+2*c+2*f+j)/6; m+=dt*(b+2*d+2*g+k)/6
        t+=dt
        if t>=target-1e-10:
            rows.append(stat(t,h,m)); target=min(T,target+.025)
    a=np.array(rows); tt=a[:,0]; J=a[:,4]+a[:,5]; EB0=a[0,3]
    roots=[float(tt[i]-J[i]*(tt[i+1]-tt[i])/(J[i+1]-J[i])) for i in range(len(J)-1) if J[i]*J[i+1]<0]
    integ=lambda y:np.r_[0,cumulative_trapezoid(y,tt)]
    return dict(N=N,A=A,nu=nu,R=R0,r=r,T=T,fac=fac,flux_roots=roots,
        positive_flux=float(np.trapz(np.maximum(J,0),tt)/EB0),
        local_balance_error=float(np.max(abs(a[:,3]-EB0-integ(J-a[:,6])))/EB0),
        global_balance_error=float(np.max(abs(a[:,1]-a[0,1]+2*nu*integ(a[:,2])))/a[0,1]),
        scalar_mass_drift=float(np.max(abs(a[:,9]-a[0,9]))),
        scalar_L2_drift=float(np.max(abs(a[:,10]-a[0,10]))),
        max_negative_marker_mass=float(np.max(a[:,13])),max_excess_marker_mass=float(np.max(a[:,14])),
        columns=['t','E','Z','EB','JP','Jnu','DB','local_rhs_remainder','EB_direct','marker_mass','marker_L2sq','marker_min','marker_max','marker_negative_mass','marker_excess_mass','divergence_spectral_max'],trace=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--N',type=int,default=24);p.add_argument('--A',type=float,default=1)
    p.add_argument('--nu',type=float,default=.07);p.add_argument('--R',type=float,default=1.45)
    p.add_argument('--r',type=float,default=.5);p.add_argument('--T',type=float,default=8)
    p.add_argument('--fac',type=float,default=1);p.add_argument('--out',default='result.json')
    a=p.parse_args(); out=run(a.N,a.A,a.nu,a.R,a.r,a.T,a.fac)
    with open(a.out,'w') as f:json.dump(out,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in out.items() if k!='trace'},indent=2))
