"""Enumerate complete helical cycles in a fixed amplitude-selected set."""
from evolve import cases,nu,end
import numpy as np
from itertools import product
from scipy.integrate import trapezoid
from pathlib import Path
import sys,json

def modes(name,folder,threshold):
    k,m,d,h=cases[name]
    ts=np.arange(round(end/(2*h))+1)*2*h
    def read(i):return np.load(folder/f'{name}_{i}.npy',mmap_mode='r')
    peak=np.maximum.reduce([np.linalg.norm(read(i)[0],axis=0) for i in range(len(ts))])
    pos=np.argwhere(peak>=threshold)[:,::-1]-[0,m,d]
    waves=np.unique(np.vstack([pos,-pos]),axis=0)
    flip=waves[:,0]<0
    x,y,z=np.where(flip[:,None],-waves,waves).T
    def sample(i):
        a=read(i)[:,:,z+d,y+m,x].transpose(0,2,1)
        a[:,flip]=a[:,flip].conj()
        return a
    # Gauge need only be time-independent. Include both conjugate groups.
    unit=waves/np.linalg.norm(waves,axis=1)[:,None]
    e=np.cross(unit,np.eye(3)[np.argmin(abs(unit),axis=1)])
    e/=np.linalg.norm(e,axis=1)[:,None]
    basis=(e[:,None,:]+1j*np.array([1,-1])[:,None]*np.cross(unit,e)[:,None,:])/np.sqrt(2)
    a,da=np.array([np.einsum('amc,msc->ams',sample(i),basis.conj()) for i in range(len(ts))]).transpose(1,0,2,3)
    return ts,waves,basis,a,da

def cycles(waves):
    idx={tuple(k):i for i,k in enumerate(waves)}
    groups=[]
    for i,k in enumerate(waves):
        for j in range(i+1,len(waves)):
            l=idx.get(tuple(-k-waves[j]),-1)
            if l>j:groups.append((i,j,l))
    return np.array(groups)

def run(name,folder,threshold,trace=False):
    ts,waves,basis,a,da=modes(name,folder,threshold)
    groups=cycles(waves)
    print(name,len(waves),len(groups),flush=True)
    # K0=1, Kj=2^(.4j), j=0..2. Also track full selected cycles.
    cuts=[0,1,2**.4,2**.8]
    sums=np.zeros((len(ts),len(cuts),8))
    neutral=np.zeros(2)
    best=[]
    if trace:np.savez(folder/f'{name}_modes.npz',t=ts,k=waves,basis=basis,a=a,da=da,groups=groups)
    for offset in range(0,len(groups),256):
        block=groups[offset:offset+256]
        ind=np.repeat(block,8,axis=0)
        s=np.tile(list(product([0,1],repeat=3)),(len(block),1))
        H=basis[ind,s]
        det=np.einsum('ij,ij->i',H[:,0],np.cross(H[:,1],H[:,2]))
        L=np.sum(waves[ind]**2,axis=2)
        lam=np.sqrt(L)*(1-2*s)
        coeff=(np.roll(lam,1,axis=1)-np.roll(lam,-1,axis=1))*det[:,None]
        neutral=np.maximum(neutral,[abs(coeff.sum(1)).max(),abs((coeff*lam).sum(1)).max()])
        z=(coeff*L).sum(1)
        u,v,w=a[:,ind,s].transpose(2,0,1)
        du,dv,dw=da[:,ind,s].transpose(2,0,1)
        xyz=u*v*w
        T=z*xyz
        dT=z*(du*v*w+u*dv*w+u*v*dw)
        heat=-nu*L.sum(1)*T
        angular=(T.conj()*dT).imag
        for j,K in enumerate(cuts):
            keep=L.min(1)>K*K
            for r,f in enumerate((T.real,T.real.clip(max=0),abs(T),dT.real,heat.real,
                                  abs(angular),abs(dT-heat),np.abs(trapezoid(T,x=ts,axis=0))[None,:])):
                sums[:,j,r]+=f[:,keep].sum(1)
        # Recombine all eight before classifying a physical cycle.
        G=T.reshape(len(ts),-1,8).sum(2)
        for i in np.flatnonzero((L[::8].min(1)>cuts[-1]**2)&(abs(G).max(0)>1e-4)):
            key=waves[block[i]]
            if tuple(key.flatten())>tuple((-key[::-1]).flatten()):continue
            val=G[:,i]
            active=val.real>max(.01*abs(val).max(),1e-5)
            starts=np.flatnonzero(active & ~np.r_[False,active[:-1]])
            stops=np.flatnonzero(active & ~np.r_[active[1:],False])
            spans=[[float(ts[l]),float(ts[r])] for l,r in zip(starts,stops)]
            h=8*i+np.argmax(abs(T[:,8*i:8*i+8]).sum(0))
            peak=np.argmax(abs(T[:,h]))
            energy=coeff[h]*xyz[peak,h]
            best.append(dict(k=key.tolist(),amp=trapezoid(abs(val),x=ts),
                net=trapezoid(val.real,x=ts),negative=trapezoid(val.real.clip(max=0),x=ts),
                spans=spans,signs=(1-2*s[h]).tolist(),peak=ts[peak],phase=np.angle(T[peak,h]),
                rate=angular[peak,h]/abs(T[peak,h])**2,E=energy.real.tolist(),Z=(energy.real*L[h]).tolist()))
    best.sort(key=lambda r:-r['amp'])
    out=dict(threshold=threshold,modes=len(waves),groups=len(groups),neutral=neutral.tolist(),
             strongest=best[:12],renewals=[r for r in best if len(r['spans'])>=2][:6],cuts=cuts)
    tag=f'{name}_{threshold:g}'
    Path(tag+'.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    np.savetxt(tag+'.csv',np.c_[ts,sums.reshape(len(ts),-1)],delimiter=',',
       header='t,'+','.join(f'{q}{j}' for j in range(4) for q in 'p neg amp dp heat angular source normI'.split()),comments='')

if __name__=='__main__':run(sys.argv[1],Path(sys.argv[2]),float(sys.argv[3]),True)
