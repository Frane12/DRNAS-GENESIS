#!/usr/bin/env python3
"""N320 original accepted first-doubling stored-field diagnostic, REFINE_Q.
Input local authorized original ZIP. No trajectory re-integration."""
import numpy as np,zipfile,io,hashlib,sys,json
from scipy import fft
from scipy.integrate import simpson
p=sys.argv[1]; data=open(p,'rb').read()
digest=hashlib.sha256(data).hexdigest()
assert digest=='0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06'
z=zipfile.ZipFile(io.BytesIO(data))
files=sorted(fn for fn in z.namelist() if fn.startswith('sample_'))+['last_accepted.npz']
shape=(112,84,168); out=[]; nu=1e-8
for fn in files:
    a=np.load(io.BytesIO(z.read(fn))); k=a['k'];u=a['u']
    assert hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()==str(a['sha'])
    rho=np.linalg.norm(k,axis=1);rho2=rho*rho; mult=np.where(k[:,2]!=0,2.,1.);s=np.sum(abs(u)**2,axis=0)*mult
    U=s.sum();Z=np.dot(s,rho2)/2;loc=tuple((k[:,j]//d)%shape[j] for j,d in enumerate((3,4,2)))
    def F(v):
        ah=np.zeros((3,shape[0],shape[1],shape[2]//2+1),complex);ah[(slice(None),*loc)]=v
        om=np.zeros_like(ah);om[(slice(None),*loc)]=1j*np.cross(k,v.T).T
        w=fft.irfftn(om,s=shape,axes=(-3,-2,-1),norm='forward',workers=3)
        vv=fft.irfftn(ah,s=shape,axes=(-3,-2,-1),norm='forward',workers=3)
        c=np.stack((vv[1]*w[2]-vv[2]*w[1],vv[2]*w[0]-vv[0]*w[2],vv[0]*w[1]-vv[1]*w[0]))
        return fft.rfftn(c,axes=(-3,-2,-1),norm='forward',workers=3)[(slice(None),*loc)]
    nn=F(u);q=np.real(np.sum(np.conj(u)*nn,axis=0))*mult;Pall=np.dot(rho2,q);Dall=nu*np.dot(s,rho**4);diag=[]
    for cut in [2,4,8,16,32]:
        mask=rho>cut;v=u*mask;ff=F(v)
        p=np.dot(rho2,np.real(np.sum(np.conj(v)*ff,axis=0))*mult)
        d=nu*np.dot(s*mask,rho**4);pr=np.dot(rho2,q*mask)
        diag.append([p-d,p,d,Pall-p,Dall-d,pr-d,Pall-Dall])
    out.append(dict(t=float(a['t']),name=fn,Z=float(Z),U=float(U),sha=str(a['sha']),diag=np.asarray(diag).tolist()))
out.sort(key=lambda r:r['t']);tt=np.array([r['t'] for r in out]);y=np.array([r['diag'] for r in out]);R=out[0]['Z']
print(json.dumps(dict(R=R,endZ=out[-1]['Z'],times=tt.tolist(),rows=out,
    cols=['S','Pself','Dhigh','Pother','Dlow','Yhigh','Yfull'],cuts=[2,4,8,16,32],
    trap=(np.trapezoid(y,x=tt,axis=0)/R).tolist(),sim=(simpson(y,x=tt,axis=0)/R).tolist(),
    negativefull=int(sum(r['diag'][0][-1]<0 for r in out)),below=int(sum(r['Z']<R for r in out))),indent=2))
