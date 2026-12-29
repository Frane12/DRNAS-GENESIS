"""Stage-by-stage Duhamel sum to the two dominant pairs on the archived MAC grid.
Restart from the first accepted record and use only recorded time steps thereafter.
"""
import json
import sys
import numpy as np
from align import MAC, full_spectrum, read, step_error


def probe(path):
    run=read(path)
    n=run["n"]
    grid=MAC(n,run["nu"])
    i0,i1=run["hits"]
    # Representatives of two conjugate pairs, in xyz order.
    receivers=np.array([[1,1,0],[1,-1,0]])
    rate=grid.nu*grid.L[0,1,1]
    h=grid.h
    def coeff(u):
        a=u.sum(axis=1)
        return np.fft.fft2(a,axes=(-2,-1))[:,[1,-1],1].T/n**3
    k=np.rint(np.fft.fftfreq(n)*n)
    z,y,x=np.meshgrid(k,k,k,sparse=True,indexing="ij")
    low=x*x+y*y+z*z<=16
    p=np.argwhere(low)[:,::-1]
    p=np.where(p>n//2,p-n,p)
    q=receivers[:,None,:]-p
    lowq=np.sum(q*q,axis=2)<=16
    units=(np.sum(p*p,axis=1)==1)&(np.sum(q*q,axis=2)==1)
    D=(1-np.exp(-1j*h*receivers))/h
    pp=1+np.exp(1j*h*p)
    pq=1+np.exp(1j*h*q)
    def project(W):
        div=np.sum(D*W,axis=-1,keepdims=True)
        return W-D.conj()*div/np.sum(abs(D)**2,axis=-1,keepdims=True)
    def triads(w):
        div=np.sum(D[:,None,:]*w,axis=-1,keepdims=True)
        return w-D[:,None,:].conj()*div/np.sum(abs(D[:,None,:])**2,axis=-1,keepdims=True)
    def split(u,N,test):
        # Ordered advection in conservative form. All triads with a low input
        # are enumerated explicitly, including both orders of the mixed term.
        U=full_spectrum(u)
        a=U[:,p[:,2],p[:,1],p[:,0]].T
        b=U[:,q[:,:,2],q[:,:,1],q[:,:,0]].transpose(1,2,0)
        f=-0.25*pp*b*np.sum(D[:,None,:]*a*pq,axis=-1,keepdims=True)
        g=-0.25*pq*a*np.sum(D[:,None,:]*b*pp,axis=-1,keepdims=True)
        def select(w,mask):
            return project((mask[:,:,None]*w).sum(axis=1))
        ll=select(f,lowq)
        unit=select(f,units)
        cross=select(f+g,~lowq)
        hh=coeff(N)-ll-cross
        defect=0.
        if test:
            # Independent physical-space check on selected first stages.
            lo=np.fft.ifftn(U*low,axes=grid.axes,norm="forward").real
            one=np.fft.ifftn(U*(x*x+y*y+z*z==1),axes=grid.axes,norm="forward").real
            hi=u-lo
            defect=max(np.max(abs(unit-coeff(grid.advect(one,one)))),
                       np.max(abs(ll-coeff(grid.advect(lo,lo)))),
                       np.max(abs(hh-coeff(grid.advect(hi,hi)))))
            assert defect<1e-11
        return np.stack([unit,ll-unit,cross,hh]),float(defect),triads(f*lowq[:,:,None])

    u=grid.project(run["fields"][i0][:3])
    start=coeff(u)
    groups=np.zeros((4,2,3),complex)
    ordered=np.zeros((2,len(p),3),complex)
    factor=1.
    checks=[]
    for j in range(i0+1,i1+1):
        dt=run["f"]["dt"][j]
        r=1-rate*dt
        # SSPRK3 applied to each filtered mode: u'= -rate*u + N(u).
        def stage(w,test=False):
            N=grid.advect(w,w)
            a,err,low_low=split(w,N,test)
            if test:
                checks.append([j-1,err])
            return w+dt*(N-grid.nu*grid.Lh(w)),a,low_low
        v,a,ta=stage(u,j in (i0+1,(i0+i1)//2,i1))
        v,b,tb=stage(v)
        w=0.75*u+0.25*v
        w,c,tc=stage(w)
        u=u/3+2*w/3
        G=1/3+r/2+r**3/6
        groups=G*groups+dt*(r*r*a+r*b+4*c)/6
        ordered=G*ordered+dt*(r*r*ta+r*tb+4*tc)/6
        factor*=G
    np.testing.assert_allclose(ordered.sum(axis=1),groups[0]+groups[1],rtol=0,atol=1e-13)
    end=coeff(u)
    observed=grid.project(run["fields"][i1][:3])
    observed_end=coeff(observed)
    heat=factor*start
    combined=heat+groups.sum(axis=0)
    defect=np.max(abs(combined-end))
    assert defect<1e-11
    duration=run["f"]["t"][i1]-run["f"]["t"][i0]
    def norm2(v):
        return np.vdot(v,v).real
    def entry(v):
        return dict(relative_projection=np.vdot(heat,v).real/norm2(heat),
                    relative_norm=np.sqrt(norm2(v)/norm2(heat)))
    parts={name:entry(v) for name,v in zip(["unit_unit","other_LL","mixed","HH"],groups)}
    # Combine the two input orders, keeping each output k separate.
    rankings=[]
    for i,kout in enumerate(receivers):
        pairs={}
        for j in np.flatnonzero(lowq[i]):
            key=tuple(sorted((tuple(p[j].tolist()),tuple(q[i,j].tolist()))))
            pairs[key]=pairs.get(key,0.)+ordered[i,j]
        terms=[dict(inputs=key,projection=np.vdot(heat[i],v).real/norm2(heat[i]))
               for key,v in pairs.items()]
        terms.sort(key=lambda t: -abs(t["projection"]))
        projection=np.vdot(heat[i],groups[:2,i].sum(axis=0)).real/norm2(heat[i])
        np.testing.assert_allclose(sum(e["projection"] for e in terms),projection,rtol=0,atol=1e-13)
        rankings.append(dict(k=kout.tolist(),LL_projection=projection,largest=terms[:6],
                             rest=sum(e["projection"] for e in terms[6:])))
    return dict(file=run["name"],steps=i1-i0,k_hits=[i0,i1],duration=duration,cut=4,
                group_checks=checks,stage_sum_defect=defect,propagator=factor,
                exp_propagator=np.exp(-rate*duration),pairs_E_first=norm2(start),
                pairs_E_second=norm2(end),pairs_E_second_mobile=norm2(observed_end),
                retained_replay=norm2(end)/norm2(start),retained_mobile=norm2(observed_end)/norm2(start),
                pairs_L2_mismatch=np.sqrt(norm2(end-observed_end)/norm2(observed_end)),
                fields=step_error(u,observed),groups=parts,LL=entry(groups[0]+groups[1]),
                nonlinear=entry(groups.sum(axis=0)),end=entry(end),LL_rankings=rankings)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(probe(sys.argv[1]),indent=2,allow_nan=False))
