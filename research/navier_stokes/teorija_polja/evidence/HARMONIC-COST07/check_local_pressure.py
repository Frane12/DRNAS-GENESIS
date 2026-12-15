"""RECHARGE-CLOSURE10: exact scalar and Gaussian kernel tests, frozen-field T3 ledger."""
import sys,json,zipfile,hashlib,random,tempfile
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy import fft
from scipy.integrate import simpson
from numpy.polynomial.legendre import leggauss

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def scalar():
    rng=random.Random(15122026);eq=0
    for i in range(12000):
        x=Q(rng.randrange(1,10001),1000);z=x-1
        c=Q(0) if x<=1 else Q(1) if x>=2 else 3*z*z-2*z**3
        cp=6*z*(1-z) if 1<x<2 else Q(0)
        assert 0<=c<=1 and 0<=cp<=Q(3,2) and (x*cp-2*c)**2+2*c*c<=16*x**6
        k=Q(rng.randrange(1,10001),1000);s=2*k if i%10==0 else Q(rng.randrange(10001),1000)
        assert 4*k*max(s-k,0)<=s*s;eq+=int(4*k*max(s-k,0)==s*s)
    return dict(cases=12000,equalities=eq,violations=0)
def gaussian(x,specs):
    u=np.zeros_like(x);w=np.zeros_like(x)
    for a,c in specs:
        a=np.array(a);r=x-np.array(c);r2=np.sum(r*r,axis=-1);f=np.exp(-r2/2)[...,None]
        u+=f*np.cross(a,r);w+=f*((2-r2)[...,None]*a+r*np.sum(r*a,axis=-1)[...,None])
    return u,w
def quadrature(n,x,d,specs):
    mu,wmu=leggauss(n);az=2*np.pi*np.arange(2*n)/(2*n);m,a=np.meshgrid(mu,az,indexing='ij')
    dirs=np.stack([np.sqrt(1-m*m)*np.cos(a),np.sqrt(1-m*m)*np.sin(a),m],axis=-1).reshape(-1,3)
    ang=np.repeat(wmu,2*n)*(2*np.pi/(2*n));vals=np.zeros(2)
    for lo,hi in [(d,2*d),(2*d,12.)]:
        rg,wg=leggauss(n);r=lo+(hi-lo)*(rg+1)/2;wr=wg*(hi-lo)/2;t=r/d;q=np.clip(t-1,0,1);c=3*q*q-2*q**3;cp=6*q*(1-q)
        u,w=gaussian(np.array(x)-r[:,None,None]*dirs[None,:,:],specs);l=np.cross(u,w);s2=np.sum(u*u,axis=-1);un=np.sum(u*dirs,axis=-1)
        a1=c[:,None]*np.sum(l*dirs,axis=-1)/(4*np.pi)
        a2=(c[:,None]*s2/2+(t*cp-3*c)[:,None]*(s2/2-un*un))/(4*np.pi*r[:,None])
        vals+=np.array([np.sum(wr[:,None]*ang*a1),np.sum(wr[:,None]*ang*a2)])
    Eub=sum(np.sqrt(np.pi**1.5/2*np.dot(a,a)) for a,c in specs)**2
    return dict(n=n,d=d,x=x,direct=float(vals[0]),by_parts=float(vals[1]),defect=float(abs(vals[0]-vals[1])),bound=float(np.sqrt(3)*Eub/(np.pi*d**3)))
def kernel():
    rows=[]
    for specs in [[((0,0,1),(0,0,0))],[((0,0,1),(0,0,0)),((.3,.5,-.4),(.7,-.4,.2))]]:
        for x in [(.2,.3,.1),(1.2,-.4,.7),(-.8,.2,-.5)]:
            for d in [.4,1.1]:
                for n in [12,24,48]:
                    row=quadrature(n,x,d,specs);row['fields']=len(specs);rows.append(row)
    return dict(rows=rows,max_defect={str(n):max(r['defect'] for r in rows if r['n']==n) for n in [12,24,48]},max_bound_ratio=max(abs(r['direct'])/r['bound'] for r in rows),scope='R3 instantaneous Gaussian quadrature, radial truncation 12; not DNS or certified quadrature')
def ft(u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward')
def inv(u):return fft.irfftn(u,axes=(-3,-2,-1),norm='forward')
def ledger(path,case):
    meta=json.loads((path/case/'meta.json').read_text());states=np.load(path/case/'states.npy',mmap_mode='r');assert sha(path/case/'states.npy')==meta['hash']
    N,M,nu=meta['N'],meta['M'],meta['nu'];time,E0,Y0,_=np.array(meta['trace']).T
    f=np.rint(fft.fftfreq(N)*N);k=np.array(np.meshgrid(f,f,np.arange(N//2+1),indexing='ij'));k2=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=M)&(k2>0)
    wt=np.full((1,1,N//2+1),2.);wt[...,0]=wt[...,-1]=1.
    inds=np.ix_(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(M+1));bands=[k2<4,(k2>=4)&(k2<16),k2>=16]
    def dot(v,w):return np.sum(v*w,axis=0)
    def inner(v,w):return float(np.sum(wt*dot(v.conj(),w).real))
    def proj(v):return v*mask-k*(dot(k,v)*mask/np.maximum(k2,1.))
    def cross(v,w):return np.cross(v,w,axisa=0,axisb=0,axisc=0)
    Es=[];Ys=[];Ts=[];scal={K:[] for K in (2,4,8)};er=[]
    for fr in states:
        v=np.zeros_like(k,dtype=complex);v[(slice(None),)+inds]=fr;u=inv(v);om=inv(1j*cross(k,v));nl=proj(ft(cross(u,om)))
        parts=[v*band for band in bands];real=[inv(p) for p in parts];E=np.array([inner(p,p)/2 for p in parts]);Y=np.array([inner(p,k2*p) for p in parts]);T=np.empty((3,3))
        for j,p in enumerate(parts):
            adv=sum(u[a]*inv(1j*k[a]*p) for a in range(3))
            for i in range(3):T[i,j]=-np.mean(dot(real[i],adv))
        rhs=np.array([inner(p,nl) for p in parts]);er.append([np.max(abs(T+T.T)),np.max(abs(T.sum(1)-rhs)),abs(inner(v,nl))]);Es.append(E);Ys.append(Y);Ts.append(T)
        for K in scal:
            bh=k2>=(K/2)**2;wf=np.clip((k2-K*K)/(3*K*K),0,1)
            b=inner(bh*v,v)/2;fw=inner(wf*v,v)/2;jb=inner(bh*v,nl);jf=inner(wf*v,nl);db=inner(bh*v,k2*v);df=inner(wf*v,k2*v);z=fw-b/16;lam=31/32*nu*K*K
            p=jf-jb/16-nu*(df-db/16)+lam*z;stress=inner(bh*nl,nl/np.maximum(k2,1.))
            scal[K].append([b,fw,jb,jf,db,df,z,p,stress])
    E,Y,T=np.array(Es),np.array(Ys),np.array(Ts);err=np.array(er);residue=E[-1]-E[0]-simpson(T.sum(2)-nu*Y,x=time,axis=0)
    out=dict(case=case,N=N,dt=meta['dt'],sample_stride=meta['stride'],nu=nu,samples=len(time),state_sha=meta['hash'],E0=E[0].tolist(),E_end=E[-1].tolist(),dissipation=(nu*simpson(Y,x=time,axis=0)).tolist(),positive_transfer=simpson(np.maximum(T,0),x=time,axis=0).tolist(),return_transfer=simpson(np.maximum(-T,0),x=time,axis=0).tolist(),band_residual=residue.tolist(),energy_residual=float(abs(E[0].sum()-E[-1].sum()-nu*simpson(Y.sum(1),x=time))),max_identity_defects=np.max(err,axis=0).tolist(),identity_violations=int(np.count_nonzero(np.max(err,axis=1)>1e-10)),trace_error=float(max(np.max(abs(E.sum(1)-E0)),np.max(abs(Y.sum(1)-Y0)))),scales=[])
    for K,arr in scal.items():
        b,fw,jb,jf,db,df,z,p,stress=np.array(arr).T;lam=31/32*nu*K*K;tau=1/(nu*K*K);good=b>1e-12*E0[0];q=np.divide(fw,b,out=np.zeros_like(b),where=good);S=0.;defect=0.;nw=0;crossings=[];start=None
        for j in range(len(time)):
            if not good[j]:start=None
            elif q[j]<=1/16:start=j
            elif q[j]>=1/4 and start is not None:
                i=start;start=None;crossings.append(dict(start=float(time[i]),end=float(time[j]),B0=float(b[i]),B1=float(b[j]),loss=float(E0[i]-E0[j])))
            if z[j]<0:continue
            integ=0.
            for i in range(j-1,-1,-1):
                if time[j]-time[i]>tau+1e-12 or (i<j-1 and z[i+1]<=0):break
                h=time[i+1]-time[i];aa=(1-np.exp(-lam*h)*(1+lam*h))/(lam*lam*h);bb=-np.expm1(-lam*h)/lam-aa
                integ+=np.exp(-lam*(time[j]-time[i+1]))*(aa*p[i]+bb*p[i+1])
                if z[i]<0:break
                end=z[j]-np.exp(-lam*(time[j]-time[i]))*z[i];S=max(S,max(end,0)/max(b.max(),1e-300));defect=max(defect,abs(end-integ));nw+=1
        out['scales'].append(dict(K=K,Bmax=float(b.max()),qmax=float(q[good].max()) if np.any(good) else None,near_empty=int(np.count_nonzero(~good)),S_sampled_endpoint=float(S),windows=nw,max_source_quadrature_defect=float(defect),crossings=crossings))
    return out
if __name__=='__main__':
    field,join,out=map(Path,sys.argv[1:4]);assert sha(field)=='a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1' and sha(join)=='4c5a6b9081c0608f2afe80f8e9db097df3826e0cdfcfb06a9c3bb7578fcbdc1a'
    a=dict(scalar=scalar(),kernel=kernel(),field_sha=sha(field),joined_sha=sha(join),archive_run=49536885308,source_head='399b021b06bbb6d8d3e3605bac5519e508233961',ledger=[])
    with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(field) as z,zipfile.ZipFile(join) as j:
        assert z.testzip() is None and j.testzip() is None;root=Path(td);z.extractall(root)
        for c in ['hold36','hold48','hold_dt']:
            row=ledger(root,c);a['ledger'].append(row);print(c,row['max_identity_defects'],row['energy_residual'],flush=True)
    out.write_text(json.dumps(a,indent=2,allow_nan=False)+'\n');print(a['scalar'],a['kernel']['max_defect'])
