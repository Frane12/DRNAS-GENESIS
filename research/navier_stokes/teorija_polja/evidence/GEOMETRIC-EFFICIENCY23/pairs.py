"""Actual GEOMETRY02 initial/end |xi(x) × xi(y)| / |x−y|^(5/6) lower samples."""
import argparse,io,json,math
from pathlib import Path
import numpy as np
from scipy.fft import irfftn
from replay import archive,pick
LIMIT=.30
THRESHOLDS=(10.,20.,40.)
AXES=((1,0,0),(0,1,0),(0,0,1))
FACE=((1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1))
BODY=((1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1))

def pad(a,n):
    old=a.shape[1];m=(n-old)//2
    z=np.zeros((3,n,n,n//2+1),complex)
    z[:,m:m+old,m:m+old,:old//2+1]=np.fft.fftshift(a,axes=(1,2))
    return np.fft.ifftshift(z,axes=(1,2))
def measure(a,n,trace):
    k1=np.rint(np.fft.fftfreq(n)*n);k=(k1[:,None,None],k1[None,:,None],np.arange(n//2+1)[None,None,:])
    weights=np.ones(n//2+1);weights[1:-1]=2
    E=float(np.sum(abs(a)**2*weights)/2)
    assert math.isclose(E,trace['E'],rel_tol=1e-10)
    omega=np.array([irfftn(1j*(k[i-2]*a[i-1]-k[i-1]*a[i-2]),s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=2) for i in range(3)])
    ww=np.sqrt(np.sum(omega**2,axis=0))
    assert math.isclose(float(np.mean(ww**2)),trace['G'],rel_tol=1e-10)
    assert math.isclose(float(ww.max()),trace['omega_max'],rel_tol=1e-8)
    out={}
    for th in THRESHOLDS:
        coords=np.array(np.nonzero(ww>=th));modes=(n//64)
        res=[]
        for d in (*AXES,*FACE,*BODY):
            for m in (1,2):
                distance=2*math.pi/64*m*(sum(v*v for v in d))**.5
                if distance>LIMIT:continue
                dx=np.array(d,dtype=int)[:,None]*m*modes;target=(coords+dx)%n
                ok=ww[tuple(target)]>=th
                p=tuple(coords[:,ok]);q=tuple(target[:,ok]);num=int(ok.sum())
                row=dict(offset=d,physical_distance=distance,count=num,max_K=None)
                if num:
                    x=omega[(slice(None),)+p]/ww[p];y=omega[(slice(None),)+q]/ww[q]
                    kappa=np.linalg.norm(np.cross(x.T,y.T),axis=1)/distance**(5/6)
                    j=int(kappa.argmax())
                    row.update(max_K=float(kappa[j]),source_node=[int(s[j]) for s in p],target_node=[int(s[j]) for s in q])
                res.append(row)
        allowed=[r for r in res if r['count']]
        best=max(allowed,key=lambda x:x['max_K']) if allowed else None
        out[str(th)]=dict(best=best,points=int(coords.shape[1]),sampled_pair_count=sum(r['count'] for r in res),offsets=res)
    return dict(n=n,t=trace['t'],E=E,max_omega=float(ww.max()),samples=out,
                scope='lower bounds on K from tested periodic sampled offsets; not an upper bound or Hölder certificate')

def replay(z):
    tr=json.loads(pick(z,'trace.json'));n=tr['n'];out={}
    assert n in (128,192)
    for k,i in [('initial',0),('checkpoint',-1)]:
        with np.load(io.BytesIO(pick(z,k+'.npz')),allow_pickle=False) as f:
            a=f['v'];ns=int(f['n'])
        if ns!=n:a=pad(a,n)
        out[k]=measure(a,n,tr['rows'][i])
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('--zip',action='append',default=[]);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    o={}
    for opt in a.zip:
        k,f=opt.split('=',1)
        with archive(Path(f).read_bytes(),k) as z:o[k]=replay(z)
    a.out.write_text(json.dumps(o,indent=2,allow_nan=False))
if __name__=='__main__':main()
