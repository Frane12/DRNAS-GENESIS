"""Independent check of two Fourier interactions by filtered physical-space fluxes.

Integrate pair energy work on a fresh full 3D trajectory, from the first estimated
threshold to the second. Use all mobile time nodes strictly between the two.
"""
import json
from pathlib import Path
import sys
import numpy as np
from align import MAC, read, step_error


def analyze(filename, report):
    run=read(filename)
    n=run["n"]
    grid=MAC(n,run["nu"])
    assert report["file"]==run["name"]
    times=[q["rk4_time"] for q in report["results"]]
    t=run["f"]["t"]
    i,j=run["hits"]
    nodes=np.r_[times[0],t[i:j],times[1]]
    assert np.all(np.diff(nodes)>0)
    def event(k,s):
        u=grid.project(run["fields"][k-1][:3])
        return grid.rk4(u,s-t[k-1],2)
    u=event(i,times[0])
    target=event(j,times[1])
    rate=grid.nu*grid.L[0,1,1]
    # Both receivers k=(1,+/-1,0) have a common Laplacian eigenvalue.
    def plane(v):
        return np.fft.fft2(v.mean(axis=1),norm="forward")
    def pick(v):
        return v[:,[1,-1],1].T
    start=pick(plane(u))
    def energy120(v):
        return np.sum(abs(plane(v)[:,[2,-2],1])**2)
    first120=energy120(u)
    k=np.rint(n*np.fft.fftfreq(n))
    y,x=np.meshgrid(k,k,sparse=True,indexing="ij")
    wave=(x==0)&(abs(y)==1)
    filters=[wave|((abs(x)==1)&(abs(y)==2)),wave|((abs(x)==1)&(y==0))]
    receiver=(abs(x)==1)&(abs(y)==1)
    # Each filtered input is constant along z. Only these individual products
    # are evaluated on a plane. The time evolution still uses every 3D mode.
    def flux(V,flt):
        v=np.fft.ifft2(V*flt,norm="forward").real
        out=np.zeros_like(v)
        for c in range(3):
            for d in range(2):
                adv=v[d] if c==2 else (v[d]+np.roll(v[d],-1,-1-c))/2
                val=(v[c]+np.roll(v[c],-1,-1-d))/2
                face=adv*val
                out[c]-=(face-np.roll(face,1,-1-d))/grid.h
        # The receiver and heat vectors are solenoidal, so the pressure gradient
        # drops out of both inner products. Do not remove it in the actual RHS.
        return np.fft.fft2(out,norm="forward")
    def dot(v,w):
        return np.sum((v.conj()*w).real,axis=(-2,-1))
    checks=[]
    closure=[]
    def stage(v,dt,test=False):
        V=plane(v)
        a=pick(V)
        full=grid.advect(v,v)
        b=pick(plane(full))
        c,d=[pick(flux(V,flt)) for flt in filters]
        # Include the receivers as well and measure the exchange on all three
        # legs. Full masks include the conjugates so there is no factor two.
        legs=[]
        for flt,contrib in zip(filters,[c,d]):
            W=flux(V,flt|receiver)
            legs.append([dot(V[:,mask],W[:,mask]) for mask in (receiver,wave,flt&~wave)])
            closure.append(max(abs(sum(legs[-1])),abs(legs[-1][0]-2*dot(a,contrib))))
            assert closure[-1]<1e-12
        if test:
            # Test the pressure cancellation and the z reduction using 3D fields.
            for flt,w in zip(filters,[c,d]):
                h=np.fft.ifft2(V*flt,norm="forward").real
                r=np.broadcast_to(h[:,None],v.shape)
                diff=pick(plane(grid.advect(r,r)))-w
                checks.append(max(abs(dot(a,diff)),abs(dot(start,diff))))
                assert checks[-1]<1e-12
        nc=np.stack([c,d,b-c-d])
        work=2*dot(a,np.concatenate((nc,[-rate*a])))
        return v+dt*(full-grid.nu*grid.Lh(v)),dot(start,nc),np.r_[work,np.ravel(legs)]

    proj=np.zeros(3)
    integrals=np.zeros(10)
    factor=1.
    for index,dt in enumerate(np.diff(nodes)):
        z,a,f=stage(u,dt,index in (0,len(nodes)//2,len(nodes)-2))
        z,b,g=stage(z,dt)
        z,c,h=stage(0.75*u+0.25*z,dt)
        u=u/3+2*z/3
        r=1-rate*dt
        G=1/3+r/2+r**3/6
        factor*=G
        proj=G*proj+dt*(r*r*a+r*b+4*c)/6
        integrals+=dt*(f+g+4*h)/6
    end=pick(plane(u))
    e0=dot(start,start)
    e1=dot(end,end)
    observed=pick(plane(target))
    eo=dot(observed,observed)
    exchanges=integrals[4:].reshape(2,3)
    integrals=integrals[:4]
    remainder=e1-e0-integrals.sum()
    np.testing.assert_allclose(dot(start,end),factor*e0+proj.sum(),rtol=0,atol=2e-13)
    end120=energy120(u)
    route120=dict(E_first=first120,E_second=end120,E_second_local_RK4=energy120(target),
                  net=end120-first120,from_110_triad=exchanges[0,2],
                  balance_other_including_viscosity_and_defect=end120-first120-exchanges[0,2])
    names=["interaction_120","interaction_100","other_nonlinear","viscous"]
    return dict(file=run["name"],times=times,segments=len(nodes)-1,checks=checks,
                E_first=e0,E_final_replay=e1,E_final_local_RK4=eo,delta_E=e1-e0,
                work=dict(zip(names,integrals)),fraction_of_net_drop=dict(zip(names,integrals/(e1-e0))),
                discrete_energy_defect=remainder,energy_defect_fraction=remainder/(e1-e0),
                projected_on_heat=dict(zip(names[:3],proj/(factor*e0))),
                exchanges=[dict(zip(["pair_110","pair_010",other],v)) for other,v in
                           zip(["pair_120","pair_100"],exchanges)],
                max_exchange_defect=max(closure),route120=route120,fields=step_error(u,target))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    data=json.loads(Path(sys.argv[2]).read_text())
    print(json.dumps(analyze(sys.argv[1],data),allow_nan=False,indent=2))
