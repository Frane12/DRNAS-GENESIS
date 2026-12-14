"""Numerical cross-check of selected integer grid maxima via six unpacked real FFTs."""
from choose import *
def verify(p,record):
    import numpy as np
    from scipy.fft import irfftn
    n=128
    k=np.array(sorted(set().union(*p)),dtype=int)
    k=k[k[:,2]>=0]
    v=np.array([[sum((8>>j)*a.get(tuple(q),prev.Z6)[i] for j,a in enumerate(p))/(8*Q)
                 for i in range(6)] for q in k])
    v=v[:,:3]+1j*v[:,3:]
    norm=np.zeros((n,n,n))
    for i in range(3):
        for j in range(i,3):
            z=np.zeros((n,n,n//2+1),complex)
            z[tuple(k.T)]=0.5j*(k[:,i]*v[:,j]+k[:,j]*v[:,i])
            norm+=(1 if i==j else 2)*irfftn(z,norm='forward')**2
    exact=float(np.sqrt(norm.max()))
    grid=float(F(record['mesh']))
    diff=abs(exact-grid)
    assert diff<float(F(record['rounding']))
    return dict(numerical=exact,integer=grid,abs_diff=diff)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    import fast
    fast.enable()
    out=[]
    for lab in ('r16','r24'):
        result=json.loads((HERE41/(lab+'-self.json.out')).read_text())
        for j,(p,fa) in enumerate(series(chosen(lab),36)):
            if j in (0,11,23,27,31,34):
                out.append(dict(label=lab,cell=j+1,**verify(p,result['cells'][j]['phase'])))
    print(json.dumps(out,indent=2))
