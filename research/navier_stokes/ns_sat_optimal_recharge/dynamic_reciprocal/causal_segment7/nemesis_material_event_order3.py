"""Third-order material pressure event from progressive full-support Fourier jets.
Standard Eulerian recursion and independent anchored material recursion, no finite differences.
Every stage uses even M>2*(r+2)*K. Output structural support is exact radius (r+2)*K.
"""
import argparse,json,hashlib,math,os,shutil,tempfile,gc,time
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_material_event_timejets as T
import nemesis_axial_prospective_replay as P
base=P.base;Grid=P.Grid
Jet=T.Jet;dot=T.dot;hh=T.hh;dhv=T.dhv;Kmul=T.Kmul
def evenfast(n):
    m=fft.next_fast_len(n,real=True)
    while m%2:m=fft.next_fast_len(m+1,real=True)
    return m
def fs(n):
    f=np.rint(fft.fftfreq(n)*n).astype(np.int64)
    return f,np.arange(n//2+1,dtype=np.int64)
class Field:
    def __init__(self,a,n,K):
        self.a=a;self.n=n;self.K=K;self.f,self.z=fs(n)
        self.ix=np.flatnonzero(abs(self.f)<=K);self.iz=np.arange(K+1)
def mm(td,name,shape):
    return np.memmap(Path(td)/(name+".bin"),dtype=np.complex128,mode="w+",shape=shape)
def grid(n):
    f,z=fs(n);return (f[:,None,None],f[None,:,None],z[None,None,:])
def slices(n,K):
    for i in range(0,n,4):
        sl=slice(i,min(n,i+4));kk=K[0][sl],K[1],K[2]
        ks=kk[0]**2+kk[1]**2+kk[2]**2
        yield sl,kk,ks
def pad(field,j,n):
    dest=np.zeros((n,n,n//2+1),np.complex128)
    src=field.ix;k=field.f[src]%n;z=field.iz
    dest[np.ix_(k,k,z)]=field.a[j][np.ix_(src,src,z)]
    return dest
def inv(field,j,n,workers):
    return fft.irfftn(pad(field,j,n),s=(n,n,n),axes=(0,1,2),norm="forward",workers=workers,overwrite_x=True)
def moment(spec,pos,dirs=(),grad=False,lap=False):
    n=spec.shape[0];f,z=fs(n);K=grid(n);weights=np.ones((1,1,n//2+1));weights[...,1:-1]=2
    ps=[np.exp(1j*a*pos[j]) for j,a in enumerate((f,f,z))]
    ans=np.zeros(3) if grad else 0.
    for sl,kk,ks in slices(n,K):
        w=spec[sl]*ps[0][sl,None,None]*ps[1][None,:,None]*ps[2][None,None,:]*weights
        for d in dirs:w*=1j*sum(kk[j]*d[j] for j in range(3))
        if lap:w*=-ks
        if grad:
            for j in range(3):ans[j]-=np.sum(w.imag*kk[j],dtype=np.float64)
        else:ans+=np.sum(w.real,dtype=np.float64)
    return ans
def veval(f,pos,dirs=(),lap=False):
    return np.array([moment(f.a[j],pos,dirs,False,lap) for j in range(3)])
def make_initial(g,u,td,K,anchor=None):
    n=evenfast(2*K+2);a=mm(td,"u0",(3,n,n,n//2+1));a[:]=0
    ix=np.flatnonzero(abs(g.f)<=K);dst=g.f[ix]%n;iz=np.arange(K+1)
    for j in range(3):
        data=u[j][np.ix_(ix,ix,iz)]
        if anchor is not None:
            ff=g.f[ix];data=data*np.exp(1j*ff*anchor[0])[:,None,None]*np.exp(1j*ff*anchor[1])[None,:,None]*np.exp(1j*iz*anchor[2])[None,None,:]
        a[j][np.ix_(dst,dst,iz)]=data
        del data
    f=Field(a,n,K)
    if anchor is not None:
        v=veval(f,np.zeros(3))
        a[:,0,0,0]-=v
    a.flush();return f
def recurse(g,u,nu,td,K,order=3,anchor=None):
    fields=[make_initial(g,u,td,K,anchor)];press=[]
    for r in range(order+1):
        m=evenfast(2*(r+2)*K+2);shape=(m,m,m//2+1);KK=grid(m);limit=(r+2)*K
        print("JET3_STAGE_START",json.dumps(dict(r=r,m=m,K=K,anchored=anchor is not None)),flush=True)
        if r<order:
            F=mm(td,"F"+str(r),(3,)+shape);F[:]=0
        pressure=mm(td,"p"+str(r),shape);pressure[:]=0
        # Tensor symmetry: each unordered coordinate pair. Temporal binomial multiplicities
        # only merged when scalar product is exactly the same (i==j, l vs r-l).
        for i in range(3):
            for j in range(i,3):
                for l in range(r+1):
                    if i==j and l>r-l:continue
                    mult=math.comb(r,l)*(2 if i==j and l<r-l else 1)
                    a=inv(fields[l],i,m,g.workers)
                    if i==j and l==r-l:a*=a
                    else:
                        b=inv(fields[r-l],j,m,g.workers);a*=b;del b
                    Q=fft.rfftn(a,axes=(0,1,2),norm="forward",workers=g.workers,overwrite_x=True);del a
                    if r<order:
                        for sl,kk,ks in slices(m,KK):
                            F[j,sl]-=1j*mult*kk[i]*Q[sl]
                            if i!=j:F[i,sl]-=1j*mult*kk[j]*Q[sl]
                    else:
                        for sl,kk,ks in slices(m,KK):
                            tmp=-mult*(2 if i!=j else 1)*kk[i]*kk[j]*Q[sl]
                            pressure[sl]+=np.divide(tmp,ks,out=np.zeros_like(tmp),where=ks>0)
                    del Q
        if r<order:
            for sl,kk,ks in slices(m,KK):
                q=sum(kk[j]*F[j,sl] for j in range(3))
                dd=np.divide(q,ks,out=np.zeros_like(q),where=ks>0)
                pressure[sl]=-1j*dd
                for j in range(3):F[j,sl]-=kk[j]*dd
            for j in range(3):
                old=pad(fields[r],j,m)
                for sl,kk,ks in slices(m,KK):
                    F[j,sl]-=nu*ks*old[sl];F[j,sl]*=(ks<=limit*limit)
                del old
            new=Field(F,m,limit)
            if anchor is not None:
                # Exact centered-frame rule w^(r+1)(0)=0, without resetting the fluid or history.
                F[:,0,0,0]-=veval(new,np.zeros(3))
            F.flush();fields.append(new)
        for sl,kk,ks in slices(m,KK):pressure[sl]*=(ks<=limit*limit)
        pressure[0,0,0]=0;pressure.flush();press.append(pressure)
        print("JET3_STAGE_DONE",json.dumps(dict(r=r,m=m,K=K,anchored=anchor is not None)),flush=True)
    return fields,press
def standard_data(fields,press,x,nu,order):
    d=[]
    for X in x:
        U=veval(fields[0],X);ap=-moment(press[0],X,grad=True);a=ap+nu*veval(fields[0],X,lap=True)
        ap1=-moment(press[1],X,grad=True)-moment(press[0],X,(U,),grad=True)
        a1=ap1+nu*(veval(fields[1],X,lap=True)+veval(fields[0],X,(U,),lap=True))
        ap2=-moment(press[2],X,grad=True)-2*moment(press[1],X,(U,),grad=True)-moment(press[0],X,(U,U),grad=True)-moment(press[0],X,(a,),grad=True)
        a2=ap2+nu*(veval(fields[2],X,lap=True)+2*veval(fields[1],X,(U,),lap=True)+veval(fields[0],X,(U,U),lap=True)+veval(fields[0],X,(a,),lap=True))
        q=dict(x=X,U=U,ap=ap,a=a,ap1=ap1,a1=a1,ap2=ap2,a2=a2)
        if order==3:
            terms={"ap3_pttt":-moment(press[3],X,grad=True),"ap3_3Uptt":-3*moment(press[2],X,(U,),grad=True),"ap3_3UUpt":-3*moment(press[1],X,(U,U),grad=True),"ap3_UUUp":-moment(press[0],X,(U,U,U),grad=True),"ap3_3apt":-3*moment(press[1],X,(a,),grad=True),"ap3_3aUp":-3*moment(press[0],X,(a,U),grad=True),"ap3_a1p":-moment(press[0],X,(a1,),grad=True)}
            q.update(terms);q["ap3"]=sum(terms.values());q["u_ttt_eulerian"]=veval(fields[3],X)
        d.append(q)
    return d
def anchor_data(fields,press,X,U,nu,order):
    z=np.zeros(3);ap=[-moment(p,z,grad=True) for p in press]
    aa=[ap[j]+nu*veval(fields[j],z,lap=True) for j in range(3)]
    d=dict(x=X,U=U,ap=ap[0],ap1=ap[1],ap2=ap[2],a=aa[0],a1=aa[1],a2=aa[2])
    if order==3:d["ap3"]=ap[3]
    return d
def rawjet(data,order):
    n=order
    def J(vals):return Jet(vals[:n+1])
    U=[J([d["U"],d["a"],d["a1"]/2,d["a2"]/6]) for d in data]
    X=[J([d["x"],d["U"],d["a"]/2,d["a1"]/6]) for d in data]
    AP=[J([d["ap"],d["ap1"],d["ap2"]/2]+([d["ap3"]/6] if order==3 else [])) for d in data]
    dx=X[0]-X[1];r=dot(dx,dx).sqrt();nm=dx/r
    L=Jet([(np.eye(3)*.25 if i==0 else np.zeros((3,3)))+3*sum(np.outer(nm.c[j],nm.c[i-j]) for j in range(i+1)) for i in range(n+1)])
    A=dhv(U[0],AP[0])-dhv(U[1],AP[1]);B=U[0]-U[1];C=hh(U[0])-hh(U[1]);D=AP[0]-AP[1]
    direct=dot(A,Kmul(nm,B))+dot(C,Kmul(nm,D))
    values=[float(direct.c[i]*math.factorial(i)) for i in range(n+1)]
    def triple(a,b):
        terms={}
        for i in range(n+1):
            for j in range(n+1-i):
                k=n-i-j
                terms[f"{i}_{j}_{k}"]=float(math.factorial(n)*a.c[i]@L.c[j]@b.c[k])
        return terms
    t1=triple(A,B);t2=triple(C,D)
    # Independent axial scalar factorization, exact at invariant axis.
    uu,vv=[Jet(v.c[:,0]) for v in U];pa,pb=[Jet(v.c[:,0]) for v in AP]
    M=uu+vv;g=vv-uu;q=-g;DD=(uu+1)*(vv+1)
    CC=4*(M-1)*DD*DD+(M+2)*(M+2);NN=2*g*(2*DD*DD-M-2)
    fac=3.25*q/(2*DD*DD)*(CC*(pa-pb)-NN*(pa+pb)*.5)
    facv=[float(fac.c[i]*math.factorial(i)) for i in range(n+1)]
    return dict(values=values,terms1=t1,terms2=t2,sum_terms=math.fsum([*t1.values(),*t2.values()]),factor=facv,angular_norms=[float(np.linalg.norm(L.c[i]*math.factorial(i))) for i in range(1,n+1)])
def dense_reference(g,u,x,nu,order):
    m=evenfast(2*(order+2)*g.cut+2);h=Grid(m,g.workers);v=base.embed(u,g,h)
    fs=[v];ps=[]
    def conv(a,b):
        ar=h.inv(a);br=h.inv(b);F=np.zeros_like(a)
        for j in range(3):
            for i in range(3):F[j]-=1j*h.k[i]*h.fwd(ar[i]*br[j])
        return F
    for r in range(order+1):
        F=sum(math.comb(r,l)*conv(fs[l],fs[r-l]) for l in range(r+1))
        ps.append(-1j*h.dotk(F)*h.ki)
        if r<order:fs.append(h.project(F)-nu*h.k2*fs[r])
    # Full dense full-complex Fourier reference converted by exact Hermitian half representation,
    # same independent material moment evaluation.
    hs=[Field(a[:,:,:,:m//2+1],m,(i+1)*g.cut) for i,a in enumerate(fs)]
    return standard_data(hs,[p[:,:,:m//2+1] for p in ps],x,nu,order)
def preflight():
    g=Grid(24,2);u=base.initial(g);x=base.XINIT;nu=base.NU
    with tempfile.TemporaryDirectory() as td:
        fs,ps=recurse(g,u,nu,td,g.cut,3);a=standard_data(fs,ps,x,nu,3);del fs,ps
    b=dense_reference(g,u,x,nu,3)
    anc=[]
    for i,X in enumerate(x):
        with tempfile.TemporaryDirectory() as td:
            fs,ps=recurse(g,u,nu,td,g.cut,3,anchor=X);anc.append(anchor_data(fs,ps,X,a[i]["U"],nu,3));del fs,ps
    err={}
    for i in range(2):
        for k in ("U","ap","ap1","ap2","ap3","a","a1","a2"):
            err[f"dense{i}_{k}"]=float(np.max(abs(a[i][k]-b[i][k]))/max(1.,np.max(abs(b[i][k]))))
            err[f"anchor{i}_{k}"]=float(np.max(abs(a[i][k]-anc[i][k]))/max(1.,np.max(abs(a[i][k]))))
    ra,rb,rc=rawjet(a,3),rawjet(b,3),rawjet(anc,3)
    err["dense_event"]=max(abs(x-y)/max(1.,abs(y)) for x,y in zip(ra["values"],rb["values"]))
    err["anchor_event"]=max(abs(x-y)/max(1.,abs(y)) for x,y in zip(ra["values"],rc["values"]))
    assert max(err.values())<1.e-7,err
    print("JET3_PREFLIGHT",json.dumps(dict(errors=err,standard=ra["values"],dense=rb["values"],anchored=rc["values"])),flush=True)
def encode(d):
    return [{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in x.items()} for x in d]
def main(a):
    z=np.load(a.input);u=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);g=Grid(int(z["n"]),a.workers)
    field=hashlib.sha256(u.tobytes()).hexdigest();pair=hashlib.sha256(x.tobytes()).hexdigest()
    assert field==a.field and pair==a.pair and abs(t-a.t)<1e-12
    active=np.any(u!=0,axis=0);maxk2=int(np.max(g.k2[active]));K=math.isqrt(maxk2)
    if K*K<maxk2:K+=1
    assert K<=g.cut
    order=a.order;tmp=os.environ.get("RUNNER_TEMP") or tempfile.gettempdir()
    print("EXACT_INPUT_SUPPORT",json.dumps(dict(native_cut=g.cut,actual_K=K,active_count=int(active.sum()),disk_free=shutil.disk_usage(tmp).free)),flush=True);del active
    def disk_est(order):
        # u0, velocity derivatives plus pressure at each stage, p^last only.
        m0=evenfast(2*K+2);return 3*m0*m0*(m0//2+1)*16+sum((4 if r<order else 1)*(m:=evenfast(2*(r+2)*K+2))**2*(m//2+1)*16 for r in range(order+1))
    if order==3 and shutil.disk_usage(tmp).free<disk_est(order)+1_200_000_000:
        print("ORDER_FALLBACK",json.dumps(dict(requested=3,actual=2,needed=disk_est(3),free=shutil.disk_usage(tmp).free)),flush=True);order=2
    with tempfile.TemporaryDirectory(prefix="stagedjet-",dir=tmp) as td:
        fs,ps=recurse(g,u,nu,td,K,order);d=standard_data(fs,ps,x,nu,order);del fs,ps
    res=dict(t=t,n=g.n,cut=g.cut,actual_K=K,order=order,event="rawPressure",field_sha=field,pair_sha=pair,**rawjet(d,order),data=encode(d))
    # Write immutable standard result before optional independent anchored repeat.
    Path(a.output).write_text(json.dumps(res,indent=2,allow_nan=False))
    print("EVENTJET3",json.dumps(res,allow_nan=False),flush=True)
    if a.anchored:
        ao=min(order,a.anchor_order);anc=[]
        for i,X in enumerate(x):
            with tempfile.TemporaryDirectory(prefix="anchorjet-",dir=tmp) as td:
                fs,ps=recurse(g,u,nu,td,K,ao,anchor=X);anc.append(anchor_data(fs,ps,X,d[i]["U"],nu,ao));del fs,ps
        ar=rawjet(anc,ao);err=[x-y for x,y in zip(ar["values"],res["values"])]
        res.update(anchored_order=ao,anchored=ar,anchored_minus_standard=err,anchored_data=encode(anc))
        print("ANCHOR_COMPARE",json.dumps(dict(order=ao,anchored=ar["values"],standard=res["values"],difference=err)),flush=True)
        Path(a.output).write_text(json.dumps(res,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--preflight",action="store_true");p.add_argument("--input");p.add_argument("--field");p.add_argument("--pair");p.add_argument("--t",type=float)
    p.add_argument("--order",type=int,choices=(2,3),default=3);p.add_argument("--anchored",action="store_true");p.add_argument("--anchor-order",type=int,choices=(2,3),default=2)
    p.add_argument("--workers",type=int,default=2);p.add_argument("--output",default="eventjet3.json");a=p.parse_args()
    if a.preflight:preflight()
    else:main(a)
