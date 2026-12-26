"""Memory-safe full generated nonlinear gradient norm on actual compact spectral field.
Identity |k|²|P_k F|²=|k|²|F|²-|k·F|², only one scalar FFT at a time.
"""
import argparse,json,math,shutil,hashlib,time
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
GB=1024**3

def audit(args):
    p=Path(args.anchor);meta=json.loads(p.with_suffix(".json").read_text()) if p.with_suffix(".json").exists() else None
    digest=C.sha(p)
    if meta:assert digest==meta["checkpoint_sha256"]
    if args.sha:assert digest==args.sha
    with np.load(p) as z:
        n=int(z["n"]);nu=float(z["nu"]);t=float(z["t"]);cut=int(z["cut"])
    work=Path(args.work);work.mkdir(exist_ok=True)
    g=C.Compact(n,work,1);u=g.vector("u")
    # Compact.load source verifier uses exact original NU constant 1e-8, matched extreme.
    assert nu==C.NU
    assert abs(g.load(p,u)-t)<1e-14
    K=g.cut;M=fft.next_fast_len(4*K+2,real=True)
    while M%2:M=fft.next_fast_len(M+1,real=True)
    assert M>4*K
    shape=(M,M,M//2+1);real=M**3*8;spec=math.prod(shape)*16;scalar=max(real,spec)
    free=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
    avail=min(x for x in (free,limit-anon if limit is not None and anon is not None else limit) if x is not None)
    disk=shutil.disk_usage(work).free
    required_ram=3*scalar+int(1.0*GB);required_disk=6*real+spec+2*GB
    summary=dict(t=t,n=n,K=K,padding=M,archive_sha=digest,available_ram=avail,required_ram=required_ram,free_disk=disk,required_disk=required_disk)
    if avail<required_ram or disk<required_disk:
        summary["status"]="resource guard";return summary
    def guard():
        a=C.mem_available();b=C.mem_limit();c=C.cgroup_anon();avail=min(x for x in (a,b-c if b is not None and c is not None else b) if x is not None)
        if avail<3*scalar+int(.5*GB):raise C.ResourceStop("padded FFT RAM guard")
    flat=((g.k[0].astype(np.int64)%M)*M+g.k[1].astype(np.int64)%M)*(M//2+1)+g.k[2].astype(np.int64)
    phys=np.memmap(work/"phys_full.bin",dtype=np.float64,mode="w+",shape=(6,M,M,M))
    dot=np.memmap(work/"dot_full.bin",dtype=np.complex128,mode="w+",shape=shape);dot[:]=0;C.drop(dot,flush=True)
    def inv(values,dest):
        guard();f=np.zeros(shape,complex);v=f.reshape(-1)
        for sl in g.chunks():v[flat[sl]]=values[sl]
        y=fft.irfftn(f,s=(M,)*3,norm="forward",workers=1,overwrite_x=True);dest[:]=y;del y,f,v;C.drop(phys,flush=True)
    for i in range(3):inv(u[i],phys[i])
    cyc=((1,2),(2,0),(0,1))
    for i,(j,k) in enumerate(cyc):
        v=np.empty(g.size,complex)
        for sl in g.chunks():v[sl]=1j*(g.k[j,sl]*u[k,sl]-g.k[k,sl]*u[j,sl])
        inv(v,phys[3+i]);del v
    E=Z=A=B=0.
    for sl in g.chunks():
        ss=np.sum(abs(u[:,sl])**2,axis=0)*g.weight[sl];q=g.q[sl]
        E+=.5*float(ss.sum());Z+=float(np.sum(q*ss));A+=float(np.sum(q*q*ss));B+=float(np.sum(q*q*q*ss))
    m=A/Z;r2=rLr=0.
    for sl in g.chunks():
        ss=np.sum(abs(u[:,sl])**2,axis=0)*g.weight[sl];q=g.q[sl]
        r2+=float(np.sum(q*(q-m)**2*ss));rLr+=float(np.sum(q*q*(q-m)**2*ss))
    ff=np.rint(fft.fftfreq(M)*M).astype(np.int32);zz=np.arange(M//2+1,dtype=np.int32);w=np.ones(len(zz));w[1:-1]=2
    slab=max(1,(24*1024**2)//(M*M*8));Afull=Anative=leak=inner=shifted=P=P2=0.
    for i,(j,k) in enumerate(cyc):
        guard();f=np.empty((M,)*3,np.float64)
        for a in range(0,M,slab):
            sl=slice(a,min(a+slab,M));np.multiply(phys[j,sl],phys[3+k,sl],out=f[sl]);f[sl]-=phys[k,sl]*phys[3+j,sl]
        C.drop(phys)
        bh=fft.rfftn(f,norm="forward",workers=1,overwrite_x=True);del f
        bf=bh.reshape(-1)
        for sl in g.chunks():
            ip=(u[i,sl].conj()*bf[flat[sl]]).real*g.weight[sl];q=g.q[sl]
            inner+=float(np.sum(q*(q-m)*ip));shifted+=float(np.sum(q*(q-m)**2*ip));P+=float(np.sum(q*ip));P2+=float(np.sum(q*q*ip))
        for a in range(0,M,slab):
            sl=slice(a,min(a+slab,M));kv=[ff[sl,None,None],ff[None,:,None],zz[None,None,:]]
            ks=sum(k*k for k in kv);src=bh[sl];support=ks<=(2*K)**2
            if np.any(~support):leak=max(leak,float(np.max(abs(src[~support]))))
            src[~support]=0
            mag=abs(src)**2*ks*w[None,None,:];Afull+=float(np.sum(mag));Anative+=float(np.sum(mag,where=ks<=K*K))
            dot[sl]+=kv[i]*src
        del bh,bf;C.drop(dot,flush=True)
        print("FULL_COVARIANCE_COMPONENT",i,t,Afull,Anative,flush=True)
    Bfull=Bnative=0.
    for a in range(0,M,slab):
        sl=slice(a,min(a+slab,M));ks=ff[sl,None,None]**2+ff[None,:,None]**2+zz[None,None,:]**2
        mag=abs(dot[sl])**2*w[None,None,:];Bfull+=float(np.sum(mag));Bnative+=float(np.sum(mag,where=ks<=K*K))
    fn=Afull-Bfull;gn=Anative-Bnative;assert fn>=gn-1e-8*max(1.,fn) and gn>=0
    CN=inner/A;V=r2/A;var=B/A-m;net=CN-nu*V;Ap=2*(P2-nu*B);Zp=2*(P-nu*A);U=shifted/A;Vp=2*U-2*nu*rLr/A-(Ap/A)*V
    assert abs(V-var)<1e-8*max(1.,abs(V)) and abs(net-.5*(Ap/A-Zp/Z))<1e-8*max(1.,abs(net))
    out=dict(summary,status="success",E=E,Z=Z,A=A,B=B,m=m,mprime=2*m*net,r2=r2,rLr=rLr,m_r=rLr/r2,skew=rLr/r2-m,shifted_U=U,V=V,Vprime=Vp,C_N=CN,nuV=nu*V,net=net,P=P,P2=P2,A_prime=Ap,Z_prime=Zp,full_f2=fn,native_f2=gn,removed_f2=fn-gn,chi_full=inner/math.sqrt(fn*r2),chi_native=inner/math.sqrt(gn*r2),inner=inner,F_weighted=Afull,gradient_projection_removed=Bfull,full_generated_outside_support_leakage=leak)
    C.drop(phys,flush=True);C.drop(dot,flush=True);C.drop(u,flush=True)
    del phys,dot,u
    for f in work.glob("*.bin"):f.unlink()
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--anchor",required=True);p.add_argument("--work",default="mapped");p.add_argument("--sha");a=p.parse_args()
    try:out=audit(a)
    except C.ResourceStop as e:out={"status":"resource guard","detail":str(e)}
    print("FULL_COMPACT_COVARIANCE_RESULT",json.dumps(out),flush=True);Path("full_compact_covariance.json").write_text(json.dumps(out,indent=2))
