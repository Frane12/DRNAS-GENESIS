"""WATER-02: local mixed-phase saturation/latent heat prototype.
SI: c=(5,...), kg water/m3; T K; rho_d kg dry air/m3.
Fixed dry-air density, constant heat capacity and latent heats; no pressure work,
radiation, resolved thermal transport or calibrated precipitation microphysics.
Saturation: ECMWF Metview Tetens mixed phase (23 K interpolation).
"""
import numpy as np
import json
V,L,I,R,S=range(5)
CP=1004.; LV=2.5e6; LF=3.34e5; RV=461.5; T0=273.16

def liquid_fraction(T):
    return np.clip((T-T0+23.)/23.,0.,1.)**2

def saturation(T):
    a=liquid_fraction(T)
    ew=611.21*np.exp(17.502*(T-T0)/(T-32.19))
    ei=611.21*np.exp(22.587*(T-T0)/(T+.7))
    return (a*ew+(1-a)*ei)/(RV*T)

def enthalpy(c,T,rho):
    return rho*CP*(T-T0)+LV*c[V]-LF*(c[I]+c[S])

def adjust(c,T,rho):
    c=np.array(c,float,copy=True); T=np.asarray(T,float); rho=np.broadcast_to(rho,T.shape)
    if c.shape!=(5,)+T.shape or not np.isfinite(c).all() or np.any(c<0) or not np.isfinite(T).all() or not np.isfinite(rho).all() or np.any(rho<=0) or np.any((T<213.16)|(T>313.16)):
        raise ValueError('invalid state or outside prototype temperature range')
    H=enthalpy(c,T,rho); cloud=c[V]+c[L]+c[I]
    def state(t):
        vap=np.minimum(cloud,saturation(t)); ice=(cloud-vap)*(1-liquid_fraction(t))
        return vap,cloud-vap-ice,ice
    def residual(t):
        v,l,i=state(t); return rho*CP*(t-T0)+LV*v-LF*(i+c[S])-H
    lo=np.full(T.shape,213.16); hi=np.full(T.shape,313.16)
    if np.any(residual(lo)>0) or np.any(residual(hi)<0): raise ValueError('equilibrium outside range')
    for _ in range(50):
        mid=(lo+hi)/2; positive=residual(mid)>0
        hi=np.where(positive,mid,hi); lo=np.where(positive,lo,mid)
    t=(lo+hi)/2; c[V],c[L],c[I]=state(t)
    return c,t

def microphysics(c,T,rho,dt,tau_r=600.,tau_s=1200.,tau_evap=300.):
    if not all(np.isfinite(x) and x>0 for x in (dt,tau_r,tau_s,tau_evap)): raise ValueError('positive time constants required')
    c,T=adjust(c,T,rho); rho=np.broadcast_to(rho,T.shape); heat=rho*CP
    for i,j,tau in [(L,R,tau_r),(I,S,tau_s)]:
        x=c[i]*(-np.expm1(-dt/tau)); c[i]-=x; c[j]+=x
    x=np.minimum(c[R],np.maximum(T0-T,0)*heat/LF); c[R]-=x; c[S]+=x; T=T+LF*x/heat
    x=np.minimum(c[S],np.maximum(T-T0,0)*heat/LF); c[S]-=x; c[R]+=x; T=T-LF*x/heat
    for i,latent in [(R,LV),(S,LV+LF)]:
        lo=np.zeros_like(T); hi=np.minimum(c[i],np.maximum(T-213.16,0)*heat/latent)
        for _ in range(45):
            x=(lo+hi)/2; below=c[V]+x<saturation(T-latent*x/heat)
            lo=np.where(below,x,lo); hi=np.where(below,hi,x)
        x=lo*(-np.expm1(-dt/tau_evap)); c[i]-=x; c[V]+=x; T=T-latent*x/heat
    return adjust(c,T,rho)

def test():
    rows=[]
    def check(name,c,T,rho=1.1,dt=60.):
        c=np.array(c,float); T=np.asarray(T,float); h=enthalpy(c,T,rho); water=c.sum(axis=0)
        d,t=microphysics(c,T,rho,dt)
        mw=float(np.max(np.abs(d.sum(axis=0)-water)))
        mh=float(np.max(np.abs(enthalpy(d,t,rho)-h)))
        assert mw<1e-14 and mh<1e-8 and d.min()>=0
        assert np.max(d[V]-saturation(t))<1e-14
        rows.append(dict(case=name,water_error_kg_m3=mw,enthalpy_error_J_m3=mh,delta_T_min_K=float(np.min(t-T)),delta_T_max_K=float(np.max(t-T)),initial_species_mean=c.reshape(5,-1).mean(axis=1).tolist(),final_species_mean=d.reshape(5,-1).mean(axis=1).tolist()))
        return d,t
    d,t=check('warm condensation',[.012,0,0,0,0],280.); assert t>280 and d[L]+d[R]>0
    d,t=check('cold deposition',[.004,0,0,0,0],255.); assert t>255 and d[I]+d[S]>0
    d,t=check('dry cloud evaporation',[.001,.001,0,0,0],285.); assert t<285 and d[V]>.001
    d,t=check('snow sublimation',[.0001,0,0,0,.001],255.); assert t<255 and d[V]>.0001
    d,t=check('snow melting',[.005,0,0,0,.001],280.); assert d[R]>0
    d,t=check('rain freezing',[.002,0,0,.001,0],260.); assert d[S]>0
    for seed in range(32):
        rng=np.random.default_rng(9000+seed); shape=(8,7,12); T=rng.uniform(240,302,shape); rho=rng.uniform(.65,1.3,shape)
        c=rng.uniform(0,.001,(5,*shape)); c[V]=saturation(T)*rng.uniform(.2,1.6,shape)
        check('random '+str(seed),c,T,rho,dt=60.)
    return rows

if __name__=='__main__':
    rows=test(); print(json.dumps(rows,indent=2))
