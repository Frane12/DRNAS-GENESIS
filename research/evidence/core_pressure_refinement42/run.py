"""Time evolution of exact #319 initial fields; signed pressure-rotation budget.
Unforced periodic projected NS, RK4, strict 2/3 cut, padded polynomial diagnostics.
No claim of continuum validation or universal regularity."""
import argparse,csv,json,math,hashlib,zipfile
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument("--n",type=int,required=True)
p.add_argument("--nu",type=float,required=True)
p.add_argument("--field",type=int,choices=(0,1),required=True)
p.add_argument("--dt",type=float,default=.001)
p.add_argument("--T",type=float,default=.8)
p.add_argument("--amplitude",type=float,default=4)
p.add_argument("--early-only",action="store_true")
a=p.parse_args();n=a.n;nu=a.nu;T=a.T;dt=a.dt;out=Path("result");out.mkdir(exist_ok=True)
assert n%4==0 and nu>0 and T>0 and dt>0
with open("rotation40.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()=="40a3e62e9321e644097f82c2196e7c956ae0c0ca6af70ac4ebb6dd2dcb71c304"
with zipfile.ZipFile("rotation40.zip") as z:
    names=[s for s in z.namelist() if s=="summary.json" or s.endswith("/summary.json")]
    assert len(names)==1
    source=json.loads(z.read(names[0]))
from fractions import Fraction
modes=source["modes"][a.field]
reference={k:float(Fraction(v)) for k,v in source["fields"][a.field].items()}
def frequencies(n):
    k=fft.fftfreq(n,1/n)
    return np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
K=frequencies(n);q=np.sum(K*K,axis=0);safe=np.where(q>0,q,1)
mask=np.logical_and.reduce(abs(K)<n/3,axis=0)
weight=np.ones(n//2+1);weight[1:-1]=2
def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
def ir(x):return fft.irfftn(x,s=(n,)*3,axes=(-3,-2,-1),workers=2)
def project(U):return (U-K*np.sum(K*U,axis=0)/safe)*mask
def curl(U):return 1j*np.cross(K,U,axisa=0,axisb=0,axisc=0)
def rhs(U):return project(ft(np.cross(ir(U),ir(curl(U)),axisa=0,axisb=0,axisc=0)))-nu*q*U
def inner(U,V,w=1):return float(np.sum(np.real(np.conj(U)*V)*w*weight)/n**6)
x=np.arange(n)*2*np.pi/n;X=np.broadcast_arrays(x[:,None,None],x[None,:,None],x[None,None,:]);u=np.zeros((3,n,n,n))
for wave,b,typ in modes:
    u+=a.amplitude*np.array(b)[:,None,None,None]*(np.sin if typ==0 else np.cos)(sum(i*j for i,j in zip(wave,X)))
U=project(ft(u));del u
# 3/2 padding gives exact quadrature of degree <=4 on strict 2/3 support.
m=3*n//2;KM=frequencies(m);qm=np.sum(KM*KM,axis=0);sm=np.where(qm>0,qm,1)
def ip(v):
    b=np.zeros((*v.shape[:-3],m,m,m//2+1),complex);j=(m-n)//2
    b[...,j:j+n,j:j+n,:n//2+1]=fft.fftshift(v,axes=(-3,-2))
    b=fft.ifftshift(b,axes=(-3,-2))*(m/n)**3
    return fft.irfftn(b,s=(m,)*3,axes=(-3,-2,-1),workers=2)
def grad(V):return np.moveaxis(ip(1j*V[:,None]*K[None]),(0,1),(-2,-1))
def sym(A):return (A+A.swapaxes(-1,-2))*.5
def dot(A,B):return float(np.mean(np.sum(A*B,axis=(-2,-1))))
def meanvec(A,B):return float(np.mean(np.sum(A*B,axis=-1)))
def norm(A):return np.sqrt(max(0,dot(A,A)))
def diag(U,t):
    # Component-wise padded FFTs and chunkwise matrix algebra bound peak memory.
    W=curl(U);vol=m**3
    A=np.empty((3,3,vol));M=np.empty_like(A)
    for i in range(3):
        for j in range(3):
            A[i,j]=ip(1j*K[j]*U[i]).reshape(-1)
            M[i,j]=ip(1j*K[j]*W[i]).reshape(-1)
    w=np.stack([ip(W[i]).reshape(-1) for i in range(3)])
    src=np.zeros(vol);C=np.empty_like(A)
    P=J=I=br=bo=C2=0.;ctrace=0.
    for l in range(0,vol,32768):
        h=min(l+32768,vol);sl=slice(l,h)
        av=A[:,:,sl].transpose(2,0,1);mv=M[:,:,sl].transpose(2,0,1)
        at=av.transpose(0,2,1);mt=mv.transpose(0,2,1)
        sv=.5*(av+at);ov=.5*(av-at);cv=mv@mt-mt@mv
        src[sl]=np.sum(av*at,axis=(1,2))
        C[:,:,sl]=cv.transpose(1,2,0)
        P+=np.einsum("ni,nij,nj->",w[:,sl].T,sv,w[:,sl].T,optimize=True)/vol
        J+=np.sum(sv*cv)/vol;I+=np.sum(np.sum(mv*mv,axis=(1,2))**2)/vol
        br+=np.sum((sv@ov-ov@sv)*cv)/vol
        bo-=np.sum((ov@ov)*cv)/vol
        C2+=np.sum(cv*cv)/vol
        ctrace=max(ctrace,float(np.max(abs(np.trace(cv,axis1=1,axis2=2)))))
    ph=ft(src.reshape((m,)*3))/sm;ph[0,0,0]=0
    pressure_bound=math.sqrt(2/3)*float(np.sqrt(np.mean(src**2)*C2))
    del src,w
    bp=0.
    for i in range(3):
        for j in range(i,3):
            hp=fft.irfftn(-KM[i]*KM[j]*ph,s=(m,)*3,axes=(-3,-2,-1),workers=2).reshape(-1)
            bp-=float(np.dot(hp,C[i,j]))/vol*(1 if i==j else 2)
            del hp
    del ph
    assert abs(bp)<=pressure_bound+1e-8*max(1,pressure_bound)
    assert ctrace<1e-7*max(1,float(np.max(abs(C))))
    B=bp+br+bo
    V=rhs(U);WV=curl(V)
    # J'_S = <grad u_t,C> since C is symmetric; no full derivative tensor required.
    jd=0.
    for i in range(3):
        for j in range(3):
            sd=ip(1j*K[j]*V[i]).reshape(-1)
            jd+=float(np.dot(sd,C[i,j]))/vol
            del sd
    del C
    # Reuse A allocation for G=[S,M].
    m2=np.zeros(vol)
    for l in range(0,vol,32768):
        h=min(l+32768,vol);sl=slice(l,h)
        av=A[:,:,sl].transpose(2,0,1);mv=M[:,:,sl].transpose(2,0,1)
        sv=.5*(av+av.transpose(0,2,1));gv=sv@mv-mv@sv
        m2[sl]=np.sum(mv*mv,axis=(1,2))
        A[:,:,sl]=gv.transpose(1,2,0)
    idot=0.
    for i in range(3):
        for j in range(3):
            md=ip(1j*K[j]*WV[i]).reshape(-1)
            jd+=2*float(np.dot(md,A[i,j]))/vol
            idot+=4*float(np.dot(md,m2*M[i,j]))/vol
            del md
    del A,M,m2,WV
    E=inner(U,U)/2;Z=inner(U,U,q)/2;Q=inner(U,U,q*q);L=inner(U,U,q**3)
    f=inner(U,V,q);qd=2*inner(U,V,q*q)
    errZ=abs(f-(P-nu*Q))/max(1,abs(f),abs(P-nu*Q))
    errQ=abs(qd-2*(J-nu*L))/max(1,abs(qd),abs(2*(J-nu*L)))
    assert max(errZ,errQ)<1e-7,(t,errZ,errQ)
    pow=np.sum(abs(U)**2,axis=0)*weight
    tailQ=float(np.sum(q*q*pow*(q>=(n/4)**2)))/max(1e-300,float(np.sum(q*q*pow)))
    tailL=float(np.sum(q**3*pow*(q>=(n/4)**2)))/max(1e-300,float(np.sum(q**3*pow)))
    # Also compare a fixed physical threshold across meshes.
    tailQ12=float(np.sum(q*q*pow*(q>=12**2)))/max(1e-300,float(np.sum(q*q*pow)))
    tailL12=float(np.sum(q**3*pow*(q>=12**2)))/max(1e-300,float(np.sum(q**3*pow)))
    Y=max(J,0.)**4/(4*Z*I**2)
    return dict(t=t,E=E,Z=Z,Q=Q,L=L,P=P,J=J,I=I,B=B,pressure=bp,rotation=br,omega_squared=bo,
       pressure_bound=pressure_bound,F=f,Qdot=qd,Jdot=jd,Idot=idot,Y=Y,tailQ=tailQ,tailL=tailL,
       tailQ12=tailQ12,tailL12=tailL12,Z_balance_error=errZ,Q_balance_error=errQ)
def write(rows):
    with (out/"trace.csv").open("w") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
rows=[];t=0.;step=0;nexts=0.;maxcfl=0.
while True:
    if t+1e-10>=nexts or t>=T-1e-10:
        r=diag(U,t)
        if not rows:
            for k,exponent in (("P",3),("J",3),("Q",2),("L",2),("pressure",4),("rotation",4),("omega_squared",4)):
                expected=reference[k]*a.amplitude**exponent
                assert abs(r[k]-expected)<1e-8*max(1,abs(expected)),(k,r[k],expected)
            delta=max(r["Y"],1e-12)
        # Regularized log potential removes artificial singularities at J=0.
        jplus=max(r["J"],0.)
        gate=4*jplus**3/(jplus**4+4*delta*r["Z"]*r["I"]**2)
        dlog=gate*r["Jdot"]-r["Y"]/(delta+r["Y"])*(r["F"]/r["Z"]+2*r["Idot"]/r["I"])
        r.update(logV=math.log1p(r["Y"]/delta),logV_rate=dlog,pressure_rotation_rate=gate*r["B"],
                 other_rate=dlog-gate*r["B"],RQ=r["J"]/(nu*r["L"]),energy_loss=2*nu*r["Z"])
        rows.append(r);write(rows);print("TIME42",json.dumps(r),flush=True)
        nexts=min(T,nexts+(.0005 if t<.029999 else .005 if t<.099999 else .02))
    if t>=T-1e-10:break
    speed=sum(np.max(abs(v)) for v in ir(U));dx=2*np.pi/n
    h=min(dt,.45*dx/max(speed,1e-12),.4/(nu*np.max(q[mask])),T-t,nexts-t)
    maxcfl=max(maxcfl,h*speed/dx)
    r1=rhs(U);r2=rhs(U+h*r1/2);r3=rhs(U+h*r2/2);r4=rhs(U+h*r3)
    U=project(U+h*(r1+2*r2+2*r3+r4)/6);t+=h;step+=1
    assert np.all(np.isfinite(U))
def crosses(key):
    return [dict(t=x["t"]+(y["t"]-x["t"])*x[key]/(x[key]-y[key]),direction="down" if x[key]>0 else "up") for x,y in zip(rows,rows[1:]) if x[key]*y[key]<0]
def integral(key,transform=lambda x:x):
    return sum((y["t"]-x["t"])*(transform(x[key])+transform(y[key]))/2 for x,y in zip(rows,rows[1:]))
bint=integral("pressure_rotation_rate");oint=integral("other_rate");loggain=rows[-1]["logV"]-rows[0]["logV"]
# Separate active intervals from global total; piecewise linear interpolation for sign-crossing windows.
def active_integrals():
    totals=dict(time=0.,signed_B=0.,positive_B=0.,negative_B=0.,logV=0.,energy=0.)
    for x,y in zip(rows,rows[1:]):
        cuts=[0.,1.]
        for k in ("F","Qdot","pressure_rotation_rate"):
            if x[k]*y[k]<0:cuts.append(x[k]/(x[k]-y[k]))
        cuts=sorted(set(cuts))
        for l,h in zip(cuts,cuts[1:]):
            z=(l+h)/2;span=(h-l)*(y["t"]-x["t"])
            v=lambda k:(1-z)*x[k]+z*y[k]
            if v("F")<=0 or v("Qdot")<=0:continue
            val=v("pressure_rotation_rate")
            totals["time"]+=span;totals["signed_B"]+=span*val
            totals["positive_B"]+=span*max(0,val);totals["negative_B"]+=span*max(0,-val)
            totals["logV"]+=span*v("logV_rate");totals["energy"]+=span*v("energy_loss")
    return totals
summary=dict(N=n,nu=nu,field=a.field,amplitude=a.amplitude,dt=dt,T=t,steps=step,samples=len(rows),maxCFL=maxcfl,
    initial=rows[0],final=rows[-1],events={k:crosses(k) for k in ("B","F","Qdot","J")},
    signed_B_integral=bint,positive_B_integral=integral("pressure_rotation_rate",lambda x:max(0,x)),
    negative_B_integral=integral("pressure_rotation_rate",lambda x:max(0,-x)),other_integral=oint,
    logV_endpoint_gain=loggain,logV_quadrature_defect=loggain-bint-oint,joint_active=active_integrals(),
    energy_defect=rows[-1]["E"]-rows[0]["E"]+integral("energy_loss"),
    max_tailQ=max(r["tailQ"] for r in rows),max_tailL=max(r["tailL"] for r in rows),
    max_balance_error=max(max(r["Z_balance_error"],r["Q_balance_error"]) for r in rows),
    scope="finite periodic Galerkin trajectory; sampled crossing and integration; no R3 proof")
(out/"summary.json").write_text(json.dumps(summary,indent=2));print("PRESSURE_REFINEMENT42",json.dumps(summary),flush=True)
