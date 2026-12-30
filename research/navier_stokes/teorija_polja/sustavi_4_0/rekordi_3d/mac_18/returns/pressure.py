"""Independent padded Fourier diagnostics on the stored Galerkin fields."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy import fft
from concurrent.futures import ProcessPoolExecutor

axes=(-3,-2,-1)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def ft(a):
    return fft.rfftn(a,axes=axes,norm='forward')
def norm2(a):
    return dot(a,a)

def grid(K,pad=1):
    m=fft.next_fast_len((4*K+1)*pad,real=True)
    s=np.rint(fft.fftfreq(m)*m)
    k=[np.arange(m//2+1)[None,None,:],s[None,:,None],s[:,None,None]]
    L=norm2(k)
    mult=np.where((k[0]==0)|(k[0]*2==m),1.,2.)
    keep=np.maximum(np.maximum(abs(k[0]),abs(k[1])),abs(k[2]))<=K
    return m,k,L,mult,keep

def evaluate(grid,raw,nu,tau):
    m,k,L,mult,keep=grid
    K=raw.shape[2]-1
    def inv(v):
        return fft.irfftn(v,axes=axes,s=(m,)*3,norm='forward')
    def ip(a,b):
        return np.sum(mult*np.real(dot(a.conj(),b)))
    def curl(a):
        return 1j*cross(k,a)
    uhat=np.zeros((3,)+L.shape,complex)
    ids=np.arange(-K,K+1)%m
    uhat[:,ids[:,None],ids[None,:],:K+1]=raw.transpose(3,0,1,2)
    what=curl(uhat)
    u=inv(uhat)
    w=inv(what)
    Lu=inv(L*uhat)
    M=inv(np.array([1j*kj*uhat for kj in k]))  # M[j,i] = d_j u_i
    adv=sum(u[j]*M[j] for j in range(3))
    stretch=sum(w[j]*M[j] for j in range(3))
    ah=ft(adv)
    ph=1j*dot(k,ah)/np.where(L==0,1,L)
    N=-ah-np.array([1j*kj*ph for kj in k])
    # Galerkin remainder g in u_t + (u.grad)u = -grad p + nu Delta u + g.
    gh=-N*(~keep)
    fh=N*keep-nu*L*uhat
    P=ip(L*uhat,N)
    def derivative(v):
        return ip(L*v,N)+np.mean(dot(Lu,cross(inv(v),w)+cross(u,inv(curl(v)))))
    cutwork=derivative(gh)
    visc=derivative(-nu*L*uhat)
    # All six components of the full Hessian. No restriction to the solver cube.
    H=0.
    for i in range(3):
        for j in range(i+1):
            H+=(1 if i==j else 2)*np.sum(mult*k[i]*k[j]*(ph.conj()*ft(w[i]*w[j])).real)
    iso=np.mean(norm2(w)*inv(L*ph))/3
    growth=np.mean(norm2(stretch))
    out=dict(E=.5*ip(uhat,uhat),Z=.5*ip(what,what),P=P,D=nu*ip(L*uhat,L*uhat),
             Y=ip(L*uhat,fh),Pp=growth+H+visc+cutwork,Dp=2*nu*ip(L*uhat,L*fh),
             iso=iso,aniso=H-iso,stretch=growth,viscP=visc,cutP=cutwork,
             rms_cut=np.sqrt(ip(gh,gh)),rms_div=np.sqrt(np.sum(mult*abs(dot(k,fh))**2)),
             pressure_energy=np.sum(mult*abs(ph)**2),
             poisson=np.sqrt(np.sum(mult*abs(L*ph-1j*dot(k,ah))**2)))
    for cut in (2,4):
        low=uhat*(L<cut**2)
        a,b=inv(low),inv(curl(low))
        aa,bb=u-a,w-b
        for tag,v in [('LL',cross(a,b)),('LH_HL',cross(a,bb)+cross(aa,b)),('HH',cross(aa,bb))]:
            out[tag+str(cut)]=np.mean(dot(Lu,v))
    # Local kinetic energy through a smooth, moving vorticity mask.
    w2=norm2(w)
    chi=w2/(w2+tau)
    f=inv(fh)
    wt=inv(curl(fh))
    ct=2*tau*dot(w,wt)/(w2+tau)**2
    grad=np.array([2*tau*dot(w,inv(1j*kj*what))/(w2+tau)**2 for kj in k])
    e=norm2(u)/2
    ug=dot(u,grad)
    out.update(mask=np.mean(chi),coreE=np.mean(chi*e),coreZ=np.mean(chi*w2/2),
               move=np.mean(ct*e),transport=np.mean(ug*e),pressure=np.mean(ug*inv(ph)),
               diffusion=-nu*np.mean(sum(grad[j]*dot(u,M[j]) for j in range(3))),
               dissipation=-nu*np.mean(chi*sum(norm2(v) for v in M)),core_cut=np.mean(chi*dot(u,inv(gh))),
               local_derivative=np.mean(ct*e+chi*dot(u,f)))
    out['local_rate']=sum(out[c] for c in ('move','transport','pressure','diffusion','dissipation','core_cut'))
    out['mask_quad_error']=out['local_derivative']-out['local_rate']
    return out

plan=json.loads(Path('protocol.json').read_text())
def job(args):
    folder,name,T,sav,n,pad,indices=args
    K=(n-1)//3
    size=round(T/sav)+1
    shape=(size,2*K+1,2*K+1,K+1,3)
    raw=np.memmap(folder/(name+'.bin'),dtype=np.complex128,mode='r',shape=shape)
    src=np.genfromtxt(folder/(name+'.csv'),names=True,delimiter=',')
    step=(len(src)-1)//(size-1)
    nu=.007905729 if name=="near" else .007945 if name=="tuned" else 35/5631 if name.startswith('nem') else .004
    grid0=grid(K,pad)
    path=folder/(name+('.pad.csv' if pad>1 else '.pressure.csv'))
    with path.open('w') as stream:
        writer=None
        for i in (range(size) if indices is None else indices):
            row=src[i*step]
            obs=dict(t=row['t'],**evaluate(grid0,raw[i],nu,8*src[0]['Z']))
            obs['Yp']=obs['Pp']-obs['Dp']
            for key in ['E','Z','P','D','Y','Pp','Dp','Yp']:
                obs['err_'+key]=obs[key]-row[key]
                if abs(obs['err_'+key])>1.e-8*(1+abs(row[key])):
                    raise ValueError((folder,name,key,i,obs[key],row[key]))
            for cut in ('2','4'):
                assert abs(sum(obs[key+cut] for key in ('LL','LH_HL','HH'))-row['P'])<1.e-9
            if writer is None:
                writer=csv.DictWriter(stream,fieldnames=obs,lineterminator='\n')
                writer.writeheader()
            writer.writerow(obs)
    return path.name

if __name__=='__main__':
    root=Path(sys.argv[1])
    todo=[]
    for n,d in plan['grids']:
        folder=root/f'n{n}d{d}'
        for name,T,dt,sav in plan['runs']:
            if not (folder/(name+'.bin')).is_file(): continue
            if (folder/(name+'.bin')).stat().st_size != (round(T/sav)+1)*(2*((n-1)//3)+1)**2*((n-1)//3+1)*48:continue
            for pad in [1,2]:
                path=folder/(name+('.pad.csv' if pad>1 else '.pressure.csv'))
                count=round(T/sav)
                ii=None if pad==1 else [0,count//2,count]
                if '--overwrite' not in sys.argv and path.exists() and len(path.read_text().splitlines())==(count+2 if pad==1 else 4):continue
                todo.append((folder,name,T,sav,n,pad,ii))
    with ProcessPoolExecutor(max_workers=3) as pool:
        for x in pool.map(job,todo):print(x,flush=True)
