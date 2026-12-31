"""Upper bound the omitted total absolute helical work, including all signs."""
from evolve import Box,cases,nu,cross,dot,fft,axes
import numpy as np
from pathlib import Path
import sys

def coverage(tag,folder):
    k,m,d,h=cases[tag]
    b=Box(k,m,nu,depth=d)
    t=np.genfromtxt(tag+'.csv',names=True,delimiter=',')['t']
    def read(i):return np.load(folder/f'{tag}_{i}.npy',mmap_mode='r')[0]
    peak=np.maximum.reduce([np.linalg.norm(read(i),axis=0) for i in range(len(t))])
    rad=np.sqrt(b.L)
    grid=np.zeros((*b.shape[:2],b.shape[2]//2+1),complex)
    def I(q):
        grid[b.p]=q
        return fft.irfftn(grid,s=b.shape,axes=axes,norm='forward')
    def bound(a):return np.mean(I(a)*I(rad*a)*I(b.L*a))
    rows=[]
    for i,time in enumerate(t):
        u=read(i)
        rot=1j*cross(b.w,u)/np.maximum(1,rad)
        a=(np.linalg.norm(u+rot,axis=0)+np.linalg.norm(u-rot,axis=0))*.5
        a*=rad>2**.8
        full=bound(a)
        rows.append([time,full,*(full-bound(a*(peak>=q)) for q in [.0005,.0002,.00005])])
    np.savetxt(tag+'_coverage.csv',rows,delimiter=',',header='t,majorant,missing5,missing2,missing05',comments='')
    for q,r in [(.0005,2),(.0002,3),(.00005,4)]:
        data=np.genfromtxt(f'{tag}_{q:g}.csv',names=True,delimiter=',')
        integ=lambda y:np.trapezoid(y,x=t)
        err=integ(np.array(rows)[:,r])
        amp=integ(data['amp3'])
        print(tag,q,err,amp,data['normI3'][0]/(amp+err),integ(data['p3'])/(amp+err))
if __name__=='__main__':
    for name in ['half','C']:coverage(name,Path(sys.argv[1]))
