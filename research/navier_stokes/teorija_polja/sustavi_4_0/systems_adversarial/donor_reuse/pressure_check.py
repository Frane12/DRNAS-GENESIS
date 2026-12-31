"""Recontract all three archived first records. No interpolation of trajectories."""
import io
import json
import hashlib
import sys
import zipfile
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.integrate import simpson

SHA = {
    'N320-primary': '0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06',
    'N320-half': '880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d',
    'N352-spatial': '74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05',
}
shape = (160,120,240)
spacing = (3,4,2)
axes = (-3,-2,-1)
def inv(a):
    return fft.irfftn(a, s=shape, axes=axes, norm='forward', workers=3)
def fwd(a):
    return fft.rfftn(a, axes=axes, norm='forward', workers=3)
def cross(x,y):
    return np.cross(x,y,axisa=0,axisb=0,axisc=0)
def dot(a,b):
    return np.einsum('i...,i...->...',a,b)
def row(a):
    k, u, nu = a['k'], a['u'], float(a['nu'])
    sha = hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
    assert sha == str(a['sha']) and nu == 1e-8
    assert np.all(k%spacing == 0) and np.all(4*np.max(abs(k)//spacing,axis=0)<shape)
    grid = tuple((k[:,j]//d)%shape[j] for j,d in enumerate(spacing))
    ix = (slice(None),*grid)
    l = np.sum(k*k, axis=1)
    w = np.where(k[:,2]!=0,2.,1.)
    def field(v):
        h = np.zeros((3,shape[0],shape[1],shape[2]//2+1),complex)
        h[ix] = v
        return inv(h)
    def pair(v,f):
        return np.dot(w*l,dot(v.conj(),f).real)
    om = 1j*cross(k.T,u)
    v, omega = field(u), field(om)
    rotational = fwd(cross(v,omega))
    P = pair(u,rotational[ix])
    power = w*dot(u.conj(),u).real
    Z, D = np.dot(power,l)/2, nu*np.dot(power,l*l)
    # a_p = -grad p = grad(|u|^2/2) - (I-Pi)(u x curl u).
    # All quadratic modes, including those outside the stored Galerkin subspace.
    freq = [(fft.fftfreq if j<2 else fft.rfftfreq)(n,1/n)*spacing[j]
            for j,n in enumerate(shape)]
    wave = np.meshgrid(*freq,indexing='ij',sparse=True)
    square = sum(q*q for q in wave)
    pot = 1j*fwd(.5*dot(v,v))-sum(q*r for q,r in zip(wave,rotational))/np.where(square,square,1)
    del rotational
    acc = np.stack([inv(q*pot) for q in wave])
    pressure_Z = np.mean(dot(acc,field(l*u)))
    B = np.zeros_like(omega)
    for j in range(3):
        B -= omega[j]*field(1j*k[:,j]*om)
    B1 = np.mean(np.sqrt(dot(B,B)))
    adv_test = np.mean(dot(acc,B))
    err = np.mean(dot(v,B))-P
    assert abs(err)<1e-8 and abs(pressure_Z)<1e-8
    assert B1 <= np.sqrt(2*Z*D/nu)*(1+1e-10)
    r = dict(t=float(a['t']),sha=sha,Z=Z,Y=P-D,P=P,D=D,pressure_Z=pressure_Z,
             err_B=err,B1=B1,velocity_B=P/B1,pressure_B=adv_test,
             pressure_B_normalized=adv_test/B1)
    del B,acc,omega,pot,v
    for K in (2,4):
        mask = l>K*K
        F = fwd(cross(field(u*mask),field(om*mask)))[ix]
        selfP, selfD = pair(u*mask,F),nu*np.dot(power*mask,l*l)
        r['Q'+str(K)] = selfP-selfD
        r['difference'+str(K)] = (P-selfP)-(D-selfD)
    return r

def run(root,name):
    path = root/f'refined-first-doubling-{name}.zip'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA[name]
    with zipfile.ZipFile(path) as src:
        names=sorted(f for f in src.namelist() if f.startswith('sample_'))+['last_accepted.npz']
        assert len(names)==15
        rs=[]
        for f in names:
            r = row(np.load(io.BytesIO(src.read(f))))
            print(name,f,r['err_B'],r['pressure_B_normalized'],flush=True)
            rs.append(r)
    t = np.array([r['t'] for r in rs])
    assert np.all(np.diff(t)>0)
    ret = dict(sha=SHA[name], rows=rs)
    for label,quadrature in [('trapezoid',np.trapezoid),('simpson',simpson)]:
        ret[label] = {k:float(quadrature([r[k] for r in rs],x=t)/rs[0]['Z'])
                      for k in ['Y','Q2','Q4','difference2','difference4']}
        for K in ['2','4']:
            q = ret[label]
            assert abs(q['difference'+K]-(q['Y']-q['Q'+K])) < 1e-12
    return ret

if __name__ == '__main__':
    dest = Path(sys.argv[2])
    dest.mkdir(parents=True,exist_ok=True)
    for name in SHA:
        out = run(Path(sys.argv[1]),name)
        (dest/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
