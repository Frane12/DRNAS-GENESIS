"""Coupled WATER-01/02 synthetic column. No air flow; prescribed top inflow.
Latent energy carried by water species accounted at open boundaries.
Dry-air sensible energy stays local; not a full atmospheric energy solver.
"""
import numpy as np
import json
from water01 import step
from water02 import microphysics, saturation, enthalpy, LV, LF, V,L,I,R,S

def run(dt, import_precip):
    shape=(1,1,24); spacing=(100.,100.,100.); volume=np.prod(spacing); area=spacing[0]*spacing[1]
    T=np.linspace(276.,255.,24).reshape(shape); rho=np.ones(shape)
    c=np.zeros((5,*shape)); c[V]=.8*saturation(T)
    wind=tuple(np.zeros(tuple(n+(i==a) for i,n in enumerate(shape))) for a in range(3))
    bc={(a,s):0. for a in range(3) for s in (0,1)}
    top=np.zeros((5,1,1)); top[S]=.0002*import_precip; top[R]=.0001*import_precip; bc[2,1]=top
    mass0=c.sum()*volume; H0=enthalpy(c,T,rho).sum()*volume
    in_mass=np.zeros(5); out_mass=np.zeros(5); precip=np.zeros(5)
    weights=np.array([LV,0,-LF,0,-LF]); max_mass=0; max_H=0
    for _ in range(round(3600/dt)):
        c,b=step(c,wind,spacing,dt,bc)
        in_mass+=b['incoming'].sum(axis=(0,1)); out_mass+=b['outgoing'].sum(axis=(0,1)); precip+=b['outgoing'][2,0]
        c,T=microphysics(c,T,rho,dt)
        max_mass=max(max_mass,abs(c.sum()*volume-mass0-in_mass.sum()+out_mass.sum()))
        max_H=max(max_H,abs(enthalpy(c,T,rho).sum()*volume-H0-weights@(in_mass-out_mass)))
    assert max_mass/max(1,mass0+in_mass.sum())<1e-12
    assert max_H/max(1,abs(H0),abs(weights)@in_mass)<1e-10
    return dict(dt=dt,import_precip=import_precip,incoming_mm=float(in_mass.sum()/area),rain_mm=float(precip[R]/area),snow_mm=float(precip[S]/area),max_water_residual_kg=float(max_mass),max_enthalpy_residual_J=float(max_H),bottom_T_C=float(T[0,0,0]-273.15),initial_bottom_T_C=2.85)
if __name__=='__main__': print(json.dumps([run(dt,im) for dt in (60,30,15) for im in (False,True)],indent=2))
