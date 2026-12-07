"""Periodic unforced 3D Navier-Stokes experiment, in dimensionless units."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates, spline_filter

NU, STRAIN, AMPLITUDE = 0.08, 2.0, 2.8
A, B = 0.72, 0.92
BOOST = np.array([0.25, -0.17, 0.12])
TAU = 2 * np.pi


def cross(a, b):
    return np.array([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
                     a[0]*b[1]-a[1]*b[0]])


class Evolution:
    def __init__(self, n, workers, dt):
        self.n, self.dx, self.workers = n, TAU/n, workers
        k = fft.fftfreq(n, 1/n)
        kz = fft.rfftfreq(n, 1/n)
        self.k = np.array(np.broadcast_arrays(k[:, None, None], k[None, :, None], kz[None, None, :]))
        self.k2 = (self.k**2).sum(axis=0)
        self.inverse = np.divide(1., self.k2, where=self.k2>0, out=np.zeros_like(self.k2))
        self.band = np.max(np.abs(self.k), axis=0)
        self.mask = self.band < n/3 - 1e-9
        self.half_heat = np.exp(-NU*dt*self.k2/2)
        x = np.arange(n)*self.dx
        x, y, z = x[:, None, None], x[None, :, None], x[None, None, :]
        cx, cy, cz = np.cos(x), np.cos(y), np.cos(z)
        sx, sy, sz = np.sin(x), np.sin(y), np.sin(z)
        blob = np.exp(-(2-cx-cy)/A**2-(1-cz)/B**2)
        # Exact Galilean shift: laboratory u(x,t)=v(x-BOOST*t,t)+BOOST.
        initial = np.array([-STRAIN/2*sx*cy*cz-AMPLITUDE*sy*blob,
                            -STRAIN/2*cx*sy*cz+AMPLITUDE*sx*blob, STRAIN*cx*cy*sz])
        self.v = self.project(self.to_modes(initial))
        self.weights = np.ones(n//2+1)*2
        self.weights[[0, -1]] = 1

    def to_modes(self, v):
        return fft.rfftn(v, axes=(-3,-2,-1), workers=self.workers)

    def field(self, v):
        return fft.irfftn(v, s=(self.n,)*3, axes=(-3,-2,-1), workers=self.workers)

    def project(self, v):
        return self.mask*(v-self.k*((self.k*v).sum(axis=0)*self.inverse))

    def rhs(self, v):
        w = 1j*cross(self.k, v)
        return self.project(self.to_modes(cross(self.field(v), self.field(w))))

    def advance(self, dt):
        # Second order integrating-factor midpoint, exact heat propagation.
        half = self.half_heat
        mid = half*(self.v + dt/2*self.rhs(self.v))
        self.v = half*(half*self.v + dt*self.rhs(mid))

    def at_origin(self, modes):
        return (modes.real*self.weights).sum(axis=(-3,-2,-1))/self.n**3

    def observe(self, t):
        v = self.v
        wh = 1j*cross(self.k, v)
        omega = self.field(wh)
        q = np.sqrt((omega**2).sum(axis=0))
        w0 = omega[:,0,0,0]
        M = np.linalg.norm(w0)
        xi = w0/M
        grad_along = self.at_origin(1j*np.einsum('i,ijkl->jkl',xi,self.k)*v)
        stretch = np.dot(xi,grad_along)*M
        visc = NU*np.dot(xi,self.at_origin(-self.k2*wh))
        energy = (abs(v)**2*self.weights).sum()/(2*self.n**6)
        wall =(np.abs(wh)**2*self.weights).sum(axis=0)
        enstrophy2 = wall.sum()/self.n**6
        divergence = np.max(np.abs((self.k*v).sum(axis=0)))/self.n**3
        center_delta = np.max(q.take([-1,0,1],0).take([-1,0,1],1).take([-1,0,1],2))-M
        if abs(xi[2]-1)>1e-8 or center_delta>1e-7*M:
            raise RuntimeError(f"tracked core lost its local axial maximum at {t}")
        lab_center = (BOOST*t) % TAU
        row=dict(t=t,n=self.n,dx=self.dx,peak=M,box_max=q.max(),stretch=stretch,
                 viscous=visc,net=stretch+visc,energy_mean=energy,omega2_mean=enstrophy2,
                 div_max_mode=divergence,high_enstrophy_fraction=wall[self.band>=.8*(self.n//3)].sum()/wall.sum(),
                 center_x=lab_center[0],center_y=lab_center[1],center_z=lab_center[2])
        # Central section normal to the local vorticity. Match the first threshold
        # exit on each ray; separately record possible reentries along a ray.
        angles=np.arange(192)*TAU/192
        cs,sn=np.cos(angles),np.sin(angles)
        radii=np.linspace(0,np.pi*.94,601)
        radii_grid=radii/self.dx
        coords=np.array([cs[:,None]*radii_grid,sn[:,None]*radii_grid])
        def sample(plane,points):
            coeff=spline_filter(plane,order=3,mode='grid-wrap')
            return map_coordinates(coeff,points,order=3,mode='grid-wrap',prefilter=False)
        # Interpolate components before taking magnitude.
        profile=np.sqrt(sum(sample(omega[j,:,:,0],coords)**2 for j in range(3)))
        # Reflection z -> -z and fourfold rotational symmetry hold for this datum.
        depth=np.array([radii_grid,-radii_grid])[...,None]
        axis_profile=np.sqrt(sum(sample(omega[j,0,0,:],depth.transpose(2,0,1))**2 for j in range(3)))
        velocity=self.field(v)
        row['max_speed']=np.sqrt((velocity**2).sum(axis=0)).max()
        for scale, tag in [(0.5,'50'),(0.8,'80')]:
            def first_exits(values):
                below=values<scale*M
                if not np.all(below.any(axis=1)):
                    raise RuntimeError("unbounded threshold section")
                j=np.argmax(below,axis=1)
                index=np.arange(len(values))
                lo,hi=values[index,j-1],values[index,j]
                return radii[j-1]+(scale*M-lo)/(hi-lo)*(radii[j]-radii[j-1])
            rt=first_exits(profile)
            r=np.sqrt(np.mean(rt**2))
            row['r'+tag]=r
            row['h'+tag]=sum(first_exits(axis_profile))
            row['r_min_cells'+tag]=min(rt)/self.dx
            row['reentry_rays'+tag]=int(np.sum(np.any((profile[:,1:]>=scale*M)&(profile[:,:-1]<scale*M),axis=1)))
            pts=np.array([cs,sn])*r/self.dx
            tangential=cs*sample(velocity[1,:,:,0],pts)-sn*sample(velocity[0,:,:,0],pts)
            row['circ'+tag]=TAU*r*np.mean(tangential)
        return row


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True)
    p.add_argument('--dt',type=float,required=True)
    p.add_argument('--end',type=float,required=True)
    p.add_argument('--sample',type=float,default=.05)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    steps=round(a.end/a.dt)
    stride=round(a.sample/a.dt)
    if stride<1 or abs(stride*a.dt-a.sample)>1e-10 or abs(steps*a.dt-a.end)>1e-10:
        raise ValueError('incompatible time steps')
    ev=Evolution(a.n,a.workers,a.dt)
    with a.out.open('w',newline='') as f:
        writer=None
        for i in range(steps+1):
            if i%stride == 0 or i==steps:
                row=ev.observe(i*a.dt)
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
            if i<steps: ev.advance(a.dt)
    print(a.n,steps,'steps completed',flush=True)


if __name__=='__main__':
    main()
