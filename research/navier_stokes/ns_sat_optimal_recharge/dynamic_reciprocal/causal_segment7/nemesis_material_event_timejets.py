"""Artifact-only material event derivatives from full Fourier/Poisson time jets.
Order 2 uses M>8K (all generated p_tt modes through 4K), order 1 M>6K.
No finite differences, no time evolution, no continuum interval or tail certificate.
"""
import argparse,json,hashlib,math,os,shutil,tempfile
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_axial_prospective_replay as P
base=P.base;Grid=P.Grid
class Jet:
    def __init__(self,c):self.c=np.asarray(c,dtype=float);self.n=len(self.c)-1
    def cast(self,b):
        if isinstance(b,Jet):return b
        return Jet([np.asarray(b,dtype=float)]+[np.zeros_like(b,dtype=float)]*self.n)
    def __add__(self,b):
        b=self.cast(b);return Jet([x+y for x,y in zip(self.c,b.c)])
    __radd__=__add__
    def __neg__(self):return Jet(-self.c)
    def __sub__(self,b):return self+-self.cast(b)
    def __rsub__(self,b):return self.cast(b)+-self
    def __mul__(self,b):
        b=self.cast(b);return Jet([sum(self.c[j]*b.c[i-j] for j in range(i+1)) for i in range(self.n+1)])
    __rmul__=__mul__
    def inv(self):
        z=[1/self.c[0]]
        for i in range(1,self.n+1):z.append(-sum(self.c[j]*z[i-j] for j in range(1,i+1))/self.c[0])
        return Jet(z)
    def __truediv__(self,b):return self*self.cast(b).inv()
    def sqrt(self):
        assert np.all(self.c[0]>0),self.c[0]
        z=[np.sqrt(self.c[0])]
        for i in range(1,self.n+1):z.append((self.c[i]-sum(z[j]*z[i-j] for j in range(1,i)))/(2*z[0]))
        return Jet(z)
def dot(a,b):
    return Jet(np.sum((a*b).c,axis=-1))
def hh(v):
    r=dot(v,v).sqrt();return v*(r*r/(r+1))
def dhv(v,A):
    r=dot(v,v).sqrt();m=r*r/(r+1);mp=r*(r+2)/((r+1)*(r+1))
    return A*m+v*(mp/r*dot(v,A))
def Kmul(n,v):return v*.25+n*(3*dot(n,v))
def event_jet(data,order,event):
    n=order+1 if event=="Sprime" else order
    def J(vals):return Jet(vals[:n+1])
    U=[];X=[];AP=[]
    for d in data:
        U.append(J([d['U'],d['a'],d['a1']/2]+([d['a2']/6] if order==2 else [])))
        X.append(J([d['x'],d['U'],d['a']/2]+([d['a1']/6] if order==2 else [])))
        ap=[d['ap'],d['ap1']]+([d['ap2']/2] if order==2 else [])
        if event=="rawPressure":AP.append(J(ap))
    dx=X[0]-X[1];rho=dot(dx,dx).sqrt();nn=dx/rho;du=U[0]-U[1];dH=hh(U[0])-hh(U[1])
    if event=="rawPressure":
        dp=AP[0]-AP[1]
        f=dot(dhv(U[0],AP[0])-dhv(U[1],AP[1]),Kmul(nn,du))+dot(dH,Kmul(nn,dp))
        return [float(f.c[i]*math.factorial(i)) for i in range(order+1)]
    S=dot(dH,Kmul(nn,du))/(rho*rho*rho)
    return [float(S.c[i+1]*math.factorial(i+1)) for i in range(order+1)]
def choose_grid(K,order):
    m=fft.next_fast_len((8 if order==2 else 6)*K+2,real=True)
    while m%2:m=fft.next_fast_len(m+1,real=True)
    return m
def native_eval(g,u,x,dirs=(),lap=False):
    ph=g.phase(x)
    for v in dirs:ph=ph*(1j*sum(g.k[j]*v[j] for j in range(3)))
    if lap:ph=ph*(-g.k2)
    return np.array([np.einsum("ijk,ijk->",u[j],ph,optimize=False).real for j in range(3)])
def stream(g,u,x,nu,order,td):
    m=choose_grid(g.cut,order);f=np.rint(fft.fftfreq(m)*m).astype(np.int64);kz=np.arange(m//2+1,dtype=np.int64)
    K=(f[:,None,None],f[None,:,None],kz[None,None,:])
    S=(m,m,m//2+1);R=(m,m,m);weights=np.ones((1,1,m//2+1));weights[...,1:-1]=2
    ix=g.f%m;iz=np.arange(g.n//2);pick=np.ix_(ix,ix,iz)
    def mm(name,dtype,sh):return np.memmap(Path(td)/(name+".bin"),dtype=dtype,mode="w+",shape=sh)
    def slices():
        for i in range(0,m,4):
            sl=slice(i,min(m,i+4));kk=(K[0][sl],K[1],K[2]);ks=kk[0]**2+kk[1]**2+kk[2]**2
            yield sl,kk,ks
    def pad(v):
        z=np.zeros(S,np.complex128);z[pick]=v[:,:,:g.n//2];return z
    def inv(z):return fft.irfftn(z,s=R,axes=(0,1,2),norm="forward",workers=g.workers)
    def fwd(v):return fft.rfftn(v,axes=(0,1,2),norm="forward",workers=g.workers)
    def moment(spec,pos,dirs=(),grad=False,lap=False,factor=1):
        ps=[np.exp(1j*a*pos[j]) for j,a in enumerate((f,f,kz))]
        ans=np.zeros(3) if grad else 0.
        for sl,kk,ks in slices():
            z=spec[sl]*ps[0][sl,None,None]*ps[1][None,:,None]*ps[2][None,None,:]*weights*factor
            for v in dirs:z*=1j*sum(kk[j]*v[j] for j in range(3))
            if lap:z*=-ks
            if grad:
                for j in range(3):ans[j]-=np.sum(z.imag*kk[j],dtype=np.float64)
            else:ans+=np.sum(z.real,dtype=np.float64)
        return ans
    U=mm("U",np.float64,(3,)+R);W=mm("W",np.float64,(3,)+R)
    F=mm("F",np.complex128,(3,)+S);div=mm("div",np.complex128,S)
    for j in range(3):U[j]=inv(pad(u[j]))
    U.flush()
    def convection(first,second=None):
        for j in range(3):
            F[j]=0
            for i in range(3):
                if second is None:v=first[i]*first[j]
                else:
                    v=first[i]*second[j];v+=second[i]*first[j]
                Q=fwd(v);del v
                for sl,kk,ks in slices():F[j,sl]-=1j*kk[i]*Q[sl]
                del Q
        F.flush()
        for sl,kk,ks in slices():
            q=sum(kk[j]*F[j,sl] for j in range(3))
            div[sl]=np.divide(q,ks,out=np.zeros_like(q),where=ks>0)
        div.flush()
    convection(U)
    data=[]
    for pos in x:
        v=native_eval(g,u,pos);ap=-moment(div,pos,grad=True,factor=-1j)
        lapu=native_eval(g,u,pos,lap=True);a=ap+nu*lapu
        apU=-moment(div,pos,dirs=(v,),grad=True,factor=-1j)
        apUU=-moment(div,pos,dirs=(v,v),grad=True,factor=-1j) if order==2 else None
        apa=-moment(div,pos,dirs=(a,),grad=True,factor=-1j) if order==2 else None
        data.append(dict(x=pos,U=v,ap=ap,a=a,lapu=lapu,apU=apU,apUU=apUU,apa=apa,
                         lapuU=native_eval(g,u,pos,(v,),True),
                         lapuUU=native_eval(g,u,pos,(v,v),True) if order==2 else None,
                         lapua=native_eval(g,u,pos,(a,),True) if order==2 else None,
                         lapw=np.zeros(3),lapwU=np.zeros(3),lapz=np.zeros(3)))
    for j in range(3):
        q=pad(u[j]);wh=np.empty(S,np.complex128)
        for sl,kk,ks in slices():wh[sl]=F[j,sl]-kk[j]*div[sl]-nu*ks*q[sl]
        del q
        for d in data:
            d["lapw"][j]=moment(wh,d["x"],lap=True)
            if order==2:d["lapwU"][j]=moment(wh,d["x"],dirs=(d["U"],),lap=True)
        W[j]=inv(wh);del wh
    W.flush()
    print("JET_STAGE",json.dumps({"order":order,"padding":m,"stage":"full u_t+p"}),flush=True)
    convection(U,W)
    for d in data:
        d["ap1"]=-moment(div,d["x"],grad=True,factor=-1j)+d["apU"]
        d["a1"]=d["ap1"]+nu*(d["lapw"]+d["lapuU"])
        if order==2:d["aptU"]=-moment(div,d["x"],dirs=(d["U"],),grad=True,factor=-1j)
    if order==2:
        Ptt=mm("Ptt",np.complex128,S);Ptt[:]=0
        for j in range(3):
            wh=fwd(W[j]);zh=np.empty(S,np.complex128)
            for sl,kk,ks in slices():zh[sl]=F[j,sl]-kk[j]*div[sl]-nu*ks*wh[sl]
            del wh
            for d in data:d["lapz"][j]=moment(zh,d["x"],lap=True)
            zr=inv(zh);del zh
            for i in range(3):
                real=zr*U[i];real+=W[j]*W[i]
                Q=fwd(real);del real
                for sl,kk,ks in slices():
                    Ptt[sl]-=np.divide(2*kk[j]*kk[i]*Q[sl],ks,out=np.zeros_like(Q[sl]),where=ks>0)
                del Q
            del zr
        Ptt.flush()
        for d in data:
            d["ap2"]=-moment(Ptt,d["x"],grad=True)+2*d["aptU"]+d["apUU"]+d["apa"]
            d["a2"]=d["ap2"]+nu*(d["lapz"]+2*d["lapwU"]+d["lapuUU"]+d["lapua"])
        del Ptt
    print("JET_STAGE",json.dumps({"order":order,"padding":m,"stage":"full p_t" if order==1 else "full u_tt+p_tt"}),flush=True)
    del U,W,F,div
    return data,m
def dense_reference(g,u,x,nu,order):
    m=choose_grid(g.cut,order);h=Grid(m,g.workers);v=base.embed(u,g,h)
    def C(a,b):
        ar=h.inv(a);br=h.inv(b);F=np.zeros_like(a)
        for j in range(3):
            for i in range(3):F[j]-=1j*h.k[i]*h.fwd(ar[i]*br[j])
        return F
    def pp(F):return -1j*h.dotk(F)*h.ki
    F=C(v,v);p=pp(F);w=h.project(F)-nu*h.k2*v
    F1=C(v,w)+C(w,v);pt=pp(F1);z=h.project(F1)-nu*h.k2*w
    ptt=pp(C(v,z)+C(z,v)+2*C(w,w)) if order==2 else None
    def ev(a,pos,dirs=(),grad=False,lap=False):
        ph=h.phase(pos)
        for d in dirs:ph=ph*1j*sum(h.k[j]*d[j] for j in range(3))
        if lap:ph=ph*(-h.k2)
        if grad:return np.array([np.sum(a*ph*1j*h.k[j]).real for j in range(3)])
        return np.sum(a*ph,axis=(-3,-2,-1)).real
    data=[]
    for pos in x:
        U=ev(v,pos);ap=-ev(p,pos,grad=True);a=ap+nu*ev(v,pos,lap=True)
        ap1=-ev(pt,pos,grad=True)-ev(p,pos,(U,),grad=True)
        a1=ap1+nu*(ev(w,pos,lap=True)+ev(v,pos,(U,),lap=True))
        d=dict(x=pos,U=U,ap=ap,a=a,ap1=ap1,a1=a1)
        if order==2:
            ap2=-ev(ptt,pos,grad=True)-2*ev(pt,pos,(U,),grad=True)-ev(p,pos,(U,U),grad=True)-ev(p,pos,(a,),grad=True)
            a2=ap2+nu*(ev(z,pos,lap=True)+2*ev(w,pos,(U,),lap=True)+ev(v,pos,(U,U),lap=True)+ev(v,pos,(a,),lap=True))
            d.update(ap2=ap2,a2=a2)
        data.append(d)
    return data
def preflight():
    g=Grid(24,2);u=base.initial(g);x=base.XINIT.copy();nu=base.NU
    with tempfile.TemporaryDirectory() as td:a,m=stream(g,u,x,nu,2,td)
    b=dense_reference(g,u,x,nu,2)
    errs={}
    for i,(da,db) in enumerate(zip(a,b)):
        for k in ("U","ap","ap1","ap2","a","a1","a2"):errs[f"{i}_{k}"]=float(np.max(abs(da[k]-db[k]))/max(1.,np.max(abs(db[k]))))
    for event in ("rawPressure","Sprime"):
        aa=event_jet(a,2,event);bb=event_jet(b,2,event)
        errs[event]=max(abs(x-y)/max(1.,abs(y)) for x,y in zip(aa,bb))
    old=base.diag(g,u,x,0.,0.,g.energy(u)[0],.000125,True)
    errs["initial_rawPressure"]=abs(event_jet(a,2,"rawPressure")[0]-old["rawPressure"])/max(1.,abs(old["rawPressure"]))
    errs["initial_Sprime"]=abs(event_jet(a,2,"Sprime")[0]-old["crit_rate"])/max(1.,abs(old["crit_rate"]))
    assert max(errs.values())<1.e-9,errs
    print("JET_PREFLIGHT",json.dumps({"errors":errs,"rawPressure":event_jet(a,2,"rawPressure"),"Sprime":event_jet(a,2,"Sprime")}),flush=True)
def main(a):
    z=np.load(a.input);u=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);g=Grid(int(z["n"]),a.workers)
    field=hashlib.sha256(u.tobytes()).hexdigest();pair=hashlib.sha256(x.tobytes()).hexdigest()
    assert field==a.field and pair==a.pair
    assert abs(t-a.t)<1e-12
    order=a.order;tmp=os.environ.get("RUNNER_TEMP") or tempfile.gettempdir()
    m=choose_grid(g.cut,order);needed=3*m**3*8+3*m**3*8+4*m*m*(m//2+1)*16+(m*m*(m//2+1)*16 if order==2 else 0)
    if order==2 and shutil.disk_usage(tmp).free<needed+1_500_000_000:
        print("ORDER_FALLBACK",json.dumps({"requested":2,"actual":1,"free":shutil.disk_usage(tmp).free,"needed":needed}),flush=True);order=1
    with tempfile.TemporaryDirectory(prefix="nativejet-",dir=tmp) as td:d,m=stream(g,u,x,nu,order,td)
    output=event_jet(d,order,a.event)
    res=dict(t=t,n=g.n,cut=g.cut,padding=m,order=order,event=a.event,values=output,nu=nu,field_sha=field,pair_sha=pair,
        data=[{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in x.items()} for x in d])
    print("EVENTJET",json.dumps(res,allow_nan=False),flush=True)
    Path(a.output).write_text(json.dumps(res,indent=2,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--preflight",action="store_true");p.add_argument("--input");p.add_argument("--field");p.add_argument("--pair")
    p.add_argument("--t",type=float);p.add_argument("--event",choices=("rawPressure","Sprime"));p.add_argument("--order",type=int,choices=(1,2),default=2)
    p.add_argument("--workers",type=int,default=2);p.add_argument("--output",default="eventjet.json")
    a=p.parse_args()
    if a.preflight:preflight()
    else:main(a)
