"""Centered time defect plus the orthogonal missing quadratic outputs."""
from evolve import Box,cases,end,nu,dot
import numpy as np
from pathlib import Path
import sys
def defect(name,folder):
    k,m,d,h=cases[name]
    b=Box(k,m,nu,depth=d)
    a=np.genfromtxt(name+'.csv',names=True,delimiter=',')
    def field(i):return np.load(folder/f'{name}_{i}.npy',mmap_mode='r')
    def norm(u):return np.sqrt(np.sum(b.mult*dot(u.conj(),u).real))
    rows=[]
    for i in range(1,len(a)-1):
        u,f=field(i)
        dt=(field(i+1)[0]-field(i-1)[0])/(4*h)
        err=norm(dt-f)
        full=np.hypot(err,a['residual'][i])
        rows.append([a['t'][i],err,full,norm(f),norm(b.L*u)/norm(np.sqrt(b.L)*u)])
    print(name,np.max(rows,axis=0))
    np.savetxt(name+'_defect.csv',rows,delimiter=',',header='t,centered,full,tangent,k_rms',comments='')
if __name__=='__main__':
    for name in cases:defect(name,Path(sys.argv[1]))
