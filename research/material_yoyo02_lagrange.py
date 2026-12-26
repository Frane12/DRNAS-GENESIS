import argparse,json
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import map_coordinates
from scipy.stats import qmc

def run(N,A,nu,R0,r,T,fac,power,seed):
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
    # Independent positive-weight Lagrangian quadrature over the whole initial cube.
    pos=qmc.Sobol(d=3,scramble=True,seed=seed).random_base2(power).T*L-np.pi
    w0=np.exp(-((np.hypot(pos[0],pos[1])-R0)**2+pos[2]**2)/.8**2)
    def sample(field,positions):
        coords=(positions+np.pi)*(N/L)
        if field.ndim==3:
            return map_coordinates(field,coords,order=3,mode='grid-wrap',prefilter=True)
        return np.array([map_coordinates(v,coords,order=3,mode='grid-wrap',prefilter=True) for v in field])
    def velocity(h,positions):
        return sample(inv(h),positions)
    def rhs(h,m):
        u=inv(h); w=inv(1j*cross(K,h))
        # Dealiased scalar transport in conservative form; no scalar diffusion.
        dm=-1j*np.sum(K*fft(u*inv(m)),axis=0)*mask
        return proj(fft(cross(u,w)))-nu*K2*h,dm
    def stat(t,h,m,pos):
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
        # Material fluxes in volume form, no derivative of numerical marker:
        # JP=-<chi u.grad p>, Jnu=nu<chi Delta e>, DB=nu<chi |grad u|²>.
        gradp=inv(1j*K*ph)-ge
        lapu=inv(-K2*h)
        gradnorm=sum(np.sum(d*d,axis=0) for d in du)
        particle_fields=np.array([e,-np.sum(u*gradp,axis=0),
            nu*(np.sum(u*lapu,axis=0)+gradnorm),nu*gradnorm])
        pe,pjp,pjv,pdb=np.mean(sample(particle_fields,pos)*w0,axis=1)
        return [t,e.mean(),.5*np.mean(np.sum(w*w,axis=0)),np.mean(chi*e),JP,JV,DB,direct-JP-JV+DB,direct,chi.mean(),np.mean(chi**2),chi.min(),chi.max(),np.mean(np.maximum(-chi,0)),np.mean(np.maximum(chi-1,0)),float(np.max(abs(np.sum(K*h,axis=0))))/N**3,pe,pjp,pjv,pdb]
    rows=[stat(0,h,m,pos)]; t=0.; target=min(.025,T)
    while t<T-1e-10:
        vmax=np.max(np.sqrt(np.sum(inv(h)**2,axis=0)))
        dt=min(fac*.35*(L/N)/max(vmax,1e-10),fac*1.0/(nu*3*(N//3-1)**2),target-t,T-t)
        a,b=rhs(h,m); c,d=rhs(h+dt*a/2,m+dt*b/2)
        f,g=rhs(h+dt*c/2,m+dt*d/2); j,k=rhs(h+dt*f,m+dt*g)
        v1=velocity(h,pos)
        v2=velocity(h+dt*a/2,pos+dt*v1/2)
        v3=velocity(h+dt*c/2,pos+dt*v2/2)
        v4=velocity(h+dt*f,pos+dt*v3)
        pos=(pos+dt*(v1+2*v2+2*v3+v4)/6+np.pi)%L-np.pi
        h+=dt*(a+2*c+2*f+j)/6; m+=dt*(b+2*d+2*g+k)/6
        t+=dt
        if t>=target-1e-10:
            rows.append(stat(t,h,m,pos)); target=min(T,target+.025)
    a=np.array(rows); tt=a[:,0]; J=a[:,4]+a[:,5]; EB0=a[0,3]
    roots=[float(tt[i]-J[i]*(tt[i+1]-tt[i])/(J[i+1]-J[i])) for i in range(len(J)-1) if J[i]*J[i+1]<0]
    integ=lambda y:np.r_[0,cumulative_trapezoid(y,tt)]
    PJ=a[:,17]+a[:,18]; P0=a[0,16]
    proots=[float(tt[i]-PJ[i]*(tt[i+1]-tt[i])/(PJ[i+1]-PJ[i])) for i in range(len(PJ)-1) if PJ[i]*PJ[i+1]<0]
    return dict(particles=2**power,seed=seed,particle_flux_roots=proots,
        particle_positive_flux=float(np.trapz(np.maximum(PJ,0),tt)/P0),
        particle_balance_error=float(np.max(abs(a[:,16]-P0-integ(PJ-a[:,19])))/P0),
        marker_particle_energy_error=float(np.max(abs(a[:,16]-a[:,3]))/P0),
        marker_particle_flux_error=float(np.max(abs(PJ-J))/P0),
        particle_initial_weight_mean=float(w0.mean()),N=N,A=A,nu=nu,R=R0,r=r,T=T,fac=fac,flux_roots=roots,
        positive_flux=float(np.trapz(np.maximum(J,0),tt)/EB0),
        local_balance_error=float(np.max(abs(a[:,3]-EB0-integ(J-a[:,6])))/EB0),
        global_balance_error=float(np.max(abs(a[:,1]-a[0,1]+2*nu*integ(a[:,2])))/a[0,1]),
        scalar_mass_drift=float(np.max(abs(a[:,9]-a[0,9]))),
        scalar_L2_drift=float(np.max(abs(a[:,10]-a[0,10]))),
        max_negative_marker_mass=float(np.max(a[:,13])),max_excess_marker_mass=float(np.max(a[:,14])),
        columns=['t','E','Z','EB','JP','Jnu','DB','local_rhs_remainder','EB_direct','marker_mass','marker_L2sq','marker_min','marker_max','marker_negative_mass','marker_excess_mass','divergence_spectral_max','particle_EB','particle_JP','particle_Jnu','particle_DB'],trace=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--N',type=int,default=24);p.add_argument('--A',type=float,default=1)
    p.add_argument('--nu',type=float,default=.07);p.add_argument('--R',type=float,default=1.45)
    p.add_argument('--r',type=float,default=.5);p.add_argument('--T',type=float,default=8)
    p.add_argument('--fac',type=float,default=1);p.add_argument('--out',default='result.json')
    p.add_argument('--power',type=int,default=15);p.add_argument('--seed',type=int,default=19)
    a=p.parse_args(); out=run(a.N,a.A,a.nu,a.R,a.r,a.T,a.fac,a.power,a.seed)
    with open(a.out,'w') as f:json.dump(out,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in out.items() if k!='trace'},indent=2))
