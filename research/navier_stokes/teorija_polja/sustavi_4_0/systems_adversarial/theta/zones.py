"""Static partition (1 +/- cos(4y))/2. Exact Galerkin gradient storage."""
from evolve import Box,cases,nu,cross,dot
import numpy as np
from pathlib import Path
import sys

def run(tag,folder):
    k,m,d,h=cases[tag]
    b=Box(k,m,nu,depth=d)
    t=np.genfromtxt(tag+'.csv',names=True,delimiter=',')['t']
    mask=b.L>2**1.6
    rows=[]
    for i,time in enumerate(t):
        u,f=np.load(folder/f'{tag}_{i}.npy')
        U=b.inv(u)
        kinetic=b.ft(np.array([dot(U,U)*.5]))[0]
        raw=b.ft(cross(U,b.inv(1j*cross(b.w,u))))-1j*np.array([ki*kinetic for ki in b.w])
        pressure=-np.array([ki*dot(b.w,raw)*b.invL for ki in b.w])
        visc=-nu*b.L*u
        v=mask*u
        # The gradient test is -div(chi grad v). Apply the native projector
        # AFTER multiplying by the fixed label (no circular shifts).
        base=b.L*v/2
        oscill=np.zeros_like(v)
        for shift in (-4,4):
            shifted=np.roll(v,shift,axis=2)
            shifted[:,:,slice(0,4) if shift>0 else slice(-4,None),:]=0
            oscill+=shifted*(b.L-shift*b.w[1])/4
        row=[time]
        for test in (base+oscill,base-oscill):
            def ip(q):return np.sum(b.mult*dot(test.conj(),mask*q).real)
            row.extend([ip(u)/2,ip(raw),ip(pressure),ip(visc),ip(f)])
            assert abs(sum(row[-4:-1])-row[-1])<1e-10
        rows.append(row)
    data=np.array(rows)
    print(tag,data[0,[1,6]],data[-1,[1,6]],np.trapezoid(data[:,1:6],x=t,axis=0))
    np.savetxt(tag+'_zones.csv',rows,delimiter=',',
       header='t,Za,advA,pressA,viscA,rateA,Zb,advB,pressB,viscB,rateB',comments='')

if __name__=='__main__':run(sys.argv[1],Path(sys.argv[2]))
