"""Smooth divergence-free shear family on MAC positive faces, no forcing."""
import sys
import subprocess
from pathlib import Path
import numpy as np

def initial(n,epsilon,beta,phase):
    y0 = (np.arange(n)+.5)*(2*np.pi/n)
    z,y,x = np.meshgrid(y0,y0,y0,indexing="ij",sparse=True)
    u = np.empty((3,n,n,n))
    u[0] = np.sin(y)+epsilon*np.cos(z+phase)
    u[1] = epsilon*np.sin(z)
    u[2] = beta*np.cos(x)+epsilon*np.cos(y)
    return u

# name, epsilon, beta, phase, nu, end, dt, stride
pilots = [
 ('s',.12,1.,0.,.0004,10.,.025,2),
 ('a',.24,1.,0.,.0004,10.,.025,2),
 ('b',.4,1.,0.,.0004,10.,.025,2),
 ('c',.48,1.,1.1,.0006,10.,.025,2),
 ('d',.5,1.5,0.,.0006,9.,.02,2),
 ('e',.1,1.5,.4,.0002,10.,.025,2),
 ('f',.28,1.3,1.57,.0002,10.,.025,2),
 ('g',.04,1.4,0.,.000025,14.,.025,2),
]
def run(w,case,n,divide=1,save=0,folder='data'):
    tag,eps,beta,phase,nu,T,dt,stride=case
    stem=f'{tag}_{n}_{divide}'
    u0=w/(stem+'.start')
    initial(n,eps,beta,phase).tofile(u0)
    with (Path(folder)/(stem+'.csv')).open('w') as stream:
        subprocess.run([w/'mac',str(n),str(nu),str(dt/divide),str(T),str(stride),
                        u0,str(save),w/(stem+'.bin')],stdout=stream,check=True)
    print(stem,flush=True)
if __name__=='__main__':
    for case in pilots:
        run(Path(sys.argv[1]),case,24)
