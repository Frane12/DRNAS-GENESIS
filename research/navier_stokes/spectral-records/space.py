"""Direct R^3 quadrature of the localized Euler comparison field. No torus evolution."""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
import csv,sys
OUT=Path(__file__).parent/'data'
def compute(R,t,factor):
    # X=x/R and similarly for Y,Z. Keep both signs in z for cross terms.
    b=5.5
    nx=int((20+4*R)*factor)
    ny=int((32+14*R)*factor)
    nz=int(30*factor)
    x=np.arange(-nx,nx)[:,None]*b/nx
    y=np.arange(-ny,ny)[None,:]*b/ny
    Z,wt=roots_legendre(2*nz)
    sy,cy=np.sin(R*y),np.cos(R*y)
    X,Y=x/R,y/R
    acc=np.zeros(4)
    for z,weight in zip(b*Z,wt*b):
        h=z/R
        a=np.exp(-(x*x+y*y+z*z)/2)
        ax,ay,az=-a*X,-a*Y,-a*h
        th=R*x-t*a*sy
        S,C=np.sin(th),np.cos(th)
        B=C+t*a*sy*S
        u=(a*sy-ay*cy+az*B,ax*cy,a*S-ax*B)
        Bt=2*a*sy*S-t*a*a*sy**2*C
        residual=[az*Bt,np.zeros_like(a),-a*a*sy*C-ax*Bt]
        div=0
        sq=0.
        for j,q in enumerate([X,Y,h]):
            aj=-q*a
            axj=-q*ax-(j==0)*a/R**2
            ayj=-q*ay-(j==1)*a/R**2
            azj=-q*az-(j==2)*a/R**2
            sj=(j==1)*cy
            cj=-int(j==1)*sy
            e=t*(aj*sy+a*sj)
            dj=(j==0)-e
            Bj=-S*dj+e*S+t*a*sy*C*dj
            g=(aj*sy+a*sj-ayj*cy-ay*cj+azj*B+az*Bj,
               axj*cy+ax*cj, aj*S+a*C*dj-axj*B-ax*Bj)
            div=div+g[j]
            for i,gi in enumerate(g):
                sq=sq+gi**2
                residual[i]+=u[j]*gi
        acc+=weight*np.array([sum(np.sum(v*v) for v in u)/2,np.sum(sq),
                               sum(np.sum(v*v) for v in residual),np.sum(div*div)])
    E,G,H,D=acc*b**2/(nx*ny*np.pi**1.5)
    pred=1+t*t/(4*2**1.5)
    return dict(R=R,s=t,refinement=factor,nx=2*nx,ny=2*ny,nz=2*nz,
                E=E,Y=G,limit_Y=pred,err_Y=G-pred,defect=np.sqrt(H),div=np.sqrt(D))
def main():
    rows=[]
    for R in [3,6,12,24]:
        for f in (1,1.5):
            for t in (0.,2*2**.75):
                r=compute(R,t,f)
                assert r['div']<1e-12
                rows.append(r)
                print(R,f,t,*(round(r[k],10) for k in ('E','Y','defect','div')),flush=True)
    with (OUT/'space.csv').open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
