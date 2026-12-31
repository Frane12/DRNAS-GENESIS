"""Planar shear + passive vertical velocity. Exact invariant class of NS, truncated y modes."""
from pathlib import Path
import numpy as np
import csv
from scipy.special import jv

def solve(name,m,dt,nu=2.e-6,T=29.,beta=1.5):
    l=np.arange(-m,m+1)
    lam=1.+l*l
    band=np.searchsorted([4,16,64,256],lam,side='right')
    def shift(a):
        return .5*(np.r_[a[1:],0.]-np.r_[0.,a[:-1]])
    def rhs(t,a):
        return np.exp(-nu*t)*shift(a)-nu*lam*a
    a=np.zeros(l.size)
    a[m]=beta
    error=0.
    with open(Path('data')/(name+'.csv'),'w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('t,E,Z,Y,Yp,D,Dp,div,divf,tail,F0,F1,F2,F3,F4,Y0,Y1,Y2,Y3,Y4'.split(','))
        for i in range(round(T/dt)+1):
            t=i*dt
            s=np.exp(-nu*t)
            f=rhs(t,a)
            j=rhs(t,f)-nu*s*shift(a)
            def total(x,p,q):
                return np.sum(x)/2 + p*q/2
            E=total(a*a,s,s)/2
            Z=total(lam*a*a,s,s)/2
            Y=total(lam*a*f,s,-nu*s)
            Yp=total(lam*(f*f+a*j),2*s,nu**2*s)
            D=nu*total(lam**2*a*a,s,s)
            Dp=2*nu*total(lam**2*a*f,s,-nu*s)
            F=np.bincount(band,weights=.5*a*s*shift(a),minlength=5)
            Yb=np.bincount(band,weights=.5*lam*a*f,minlength=5)
            Yb[0]-=nu*s*s/2
            tail=np.sum((lam*a)**2*(abs(l)>=.8*m))*nu/(2*D)
            writer.writerow([t,E,Z,Y,Yp,D,Dp,0,0,tail,*F,*Yb])
            if not nu:error=max(error,np.linalg.norm(a-beta*jv(l,-t)))
            b=rhs(t+dt/2,a+dt*f/2)
            c=rhs(t+dt/2,a+dt*b/2)
            d=rhs(t+dt,a+dt*c)
            a+=dt*(f+2*b+2*c+d)/6
    return error
if __name__=='__main__':
    for name,m,dt in [('inv48',48,.025),('inv72',72,.025),('inv72half',72,.0125)]:
        solve(name,m,dt)
