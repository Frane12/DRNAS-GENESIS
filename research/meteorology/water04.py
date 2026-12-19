"""WATER-04: prescribed terrain-following flow + conservative open transport.
Idealized 3D ridge, constant reference density, linear dry static temperature,
not a coupled momentum solver or a reconstruction of actual Split weather.
Water-02 closure unchanged. Cell state water kg/m3; theta=T+g*z/cp (linear).
"""
import numpy as np
import json
try:
    from water02 import microphysics, saturation, CP, LV, LF, T0, V,L,I,R,S
except ImportError:
    from DRNAS_meteo_water02 import microphysics, saturation, CP, LV, LF, T0, V,L,I,R,S
G=9.81

def run(n=12, dt=30., ridge=True, imported=True, duration=3600.):
    nx,ny,nz=2*n,n//2,n; lx,ly,H=24000.,6000.,4000.
    dx,dy=lx/nx,ly/ny; area=dx*dy; rho=1.0; U=12.
    x=(np.arange(nx)+.5)*dx; y=(np.arange(ny)+.5)*dy
    terrain=(650*np.exp(-((x[:,None]-lx/2)/3500)**2)*(0.8+0.2*np.cos(2*np.pi*y[None,:]/ly))) if ridge else np.zeros((nx,ny))
    dz=(H-terrain)/nz; vol=area*dz[:,:,None]; sig=(np.arange(nz)+.5)/nz
    z=terrain[:,:,None]+(H-terrain[:,:,None])*sig
    # Stable dry static temperature, with a prescribed 5.5 K/km lapse rate.
    def env(z):
        T=276.-.0055*z; c=np.zeros((5,*z.shape)); c[V]=.94*saturation(T)
        return c,T+G*z/CP
    c,theta=env(z); left_c,left_th=env(z[0]); top_c=np.zeros((5,nx,ny)); top_c[S]=.00018*imported; top_c[R]=.00004*imported
    # Prescribed divergence-free volume flux: same x flux at both faces;
    # zero y and sigma air flux. Physical streamlines ascend/descend with terrain.
    Q=U*dy*H/nz; falls=np.array([0,0,.2,5,1.]); weights=np.array([LV,0,-LF,0,-LF]);
    def water():return float((c*vol).sum())
    def energy():return float(((rho*CP*(theta-T0)+np.einsum('s,sxyz->xyz',weights,c))*vol).sum())
    m0=water(); e0=energy(); win=wout=ein=eout=0.; precip=np.zeros((2,nx,ny)); max_m=max_e=0.
    def transport(c,theta):
        # x and vertical sedimentation fluxes, positive x and negative z respectively
        Fx=Q*np.concatenate([left_c[:,None],c],axis=1)
        Fz=-area*falls[:,None,None,None]*np.concatenate([c,top_c[...,None]],axis=3)
        Ft=rho*CP*Q*np.concatenate([(left_th-T0)[None],theta-T0],axis=0)
        ci=Fx[:,0].sum(axis=(1,2))-Fz[...,-1].sum(axis=(1,2))
        co=Fx[:,-1].sum(axis=(1,2))-Fz[...,0].sum(axis=(1,2))
        dc=-(np.diff(Fx,axis=1)+np.diff(Fz,axis=3))/vol
        dth=-np.diff(Ft,axis=0)/(rho*CP*vol)
        return dc,dth,ci,co,float(Ft[0].sum()+weights@ci),float(Ft[-1].sum()+weights@co),-Fz[[R,S],:,:,0]/area
    assert dt*(Q+area*max(falls))/vol.min()<.8
    for _ in range(round(duration/dt)):
        dc,dth,ci,co,ei,eo,p=transport(c,theta)
        c+=dt*dc; theta+=dt*dth; win+=dt*ci.sum();wout+=dt*co.sum();ein+=dt*ei;eout+=dt*eo;precip+=dt*p
        c,T=microphysics(c,theta-G*z/CP,rho,dt);theta=T+G*z/CP
        max_m=max(max_m,abs(water()-m0-win+wout)/max(1,m0+win))
        max_e=max(max_e,abs(energy()-e0-ein+eout)/max(1,abs(e0)+abs(ein)+abs(eout)))
        assert c.min()>=0 and np.isfinite(theta).all()
    assert max_m<1e-12 and max_e<1e-10
    # Report total water crossing the terrain boundary (rain + snow); cloud ice deposition tracked in wout.
    p=precip.sum(axis=0); half=nx//2
    return dict(n=n,shape=[nx,ny,nz],dt=dt,ridge=ridge,imported=imported,water_residual=max_m,static_enthalpy_residual=max_e,mean_rain_mm=float(precip[0].mean()),mean_snow_mm=float(precip[1].mean()),mean_total_mm=float(p.mean()),windward_mm=float(p[:half].mean()),leeward_mm=float(p[half:].mean()),max_mm=float(p.max()),mean_bottom_T_C=float((theta-G*z/CP)[:,:,0].mean()-273.15),max_terrain_m=float(terrain.max()),incoming_kg=float(win),outgoing_kg=float(wout),initial_kg=m0,final_kg=water())

if __name__=='__main__':
    runs=[run(n,dt,r,i) for n,dt,r,i in [(12,15,False,True),(12,15,True,True),(12,15,False,False),(12,15,True,False),(12,7.5,True,True),(18,10,True,True)]]
    print(json.dumps(runs,indent=2))
