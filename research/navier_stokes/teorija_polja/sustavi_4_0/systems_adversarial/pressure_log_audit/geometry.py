"""Re-evolve original field and audit the joint u/omega/q Gram on actual history."""
import sys,json
from pathlib import Path
import numpy as np
from scipy import fft
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'theta'))
from evolve import Box,initial,cases,nu,end,cross,dot
def run(name):
    k,m,z,h=cases['B' if name=='shift' else name]
    sh=.37 if name=='shift' else 0
    b=Box(k,m,nu,sh,depth=z);u=initial(Box(k,m,nu,depth=z))
    data=np.genfromtxt(here/(name+'.csv'),names=True,delimiter=',')
    shape=tuple(fft.next_fast_len(4*i+1,real=True) for i in (z,m,k))
    nz,ny,nx=shape;ix=np.ix_(np.arange(-z,z+1)%nz,np.arange(-m,m+1)%ny,np.arange(k+1))
    zz,yy,xx=np.ogrid[-z:z+1,-m:m+1,:k+1]
    phase=np.exp(2j*np.pi*sh*(xx/nx+yy/ny+zz/nz))
    def inv(v):
        a=np.zeros((3,nz,ny,nx//2+1),complex);a[(slice(None),)+ix]=v*phase
        return fft.irfftn(a,s=shape,axes=(-3,-2,-1),norm='forward')
    rows=[];sample=round(.05/h)
    for i in range(round(end/h)+1):
        du=b.rhs(u)
        if i%sample==0:
            row=data[i//sample];om=1j*cross(b.w,u)
            U=inv(u);O=inv(om);Q=dot(U,U)*U
            sigma=np.array([np.mean(dot(Q,U)),np.mean(dot(Q,O))])
            E=np.mean(dot(U,U)); W=np.mean(dot(O,O)); H=np.mean(dot(U,O));qn=row['K']+row['B']
            M=np.array([[E,H],[H,W]])-np.outer(sigma,sigma)/qn
            ev=np.linalg.eigvalsh(M);coeff=(row['B']/qn)**2
            gram=coeff*(sigma@np.linalg.pinv(M,rtol=1e-12,hermitian=True)@sigma)
            rem=row['chi']-gram
            assert rem>=-1e-10*max(1,row['chi']) and ev[0]>=-1e-10*max(1,ev[-1])
            if row['chi']>0:ratio=rem/row['chi']
            else:ratio=0.
            rows.append([i*h,row['chi'],gram,rem,ratio,*sigma,E,H,W,*ev])
        if i<round(end/h):u=b.step(u,du,h)
    header='t chi removed chi_star ratio q_dot_u q_dot_omega U u_dot_omega omega2 eigmin eigmax'
    rows=np.array(rows);np.savetxt(here/(name+'_geometry.csv'),rows,delimiter=',',header=header.replace(' ',','),comments='')
    out={'case':name,'min_ratio':float(rows[:,4].min()),'max_ratio':float(rows[:,4].max()),
         'ratio_end':float(rows[-1,4]),'min_eigenvalue':float(rows[:,10].min()),
         'median_fraction_removed':float(np.median(1-rows[:,4])),'samples':len(rows)}
    (here/(name+'_geometry.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(name,out,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:] or ['B','half','C','shift']:run(name)
